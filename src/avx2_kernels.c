/*
 * Hand-scheduled IEEE-754 exact AVX2+FMA numerical kernels for RADMC-3D.
 * Preserves exact double-precision arithmetic (no -ffast-math, no precision
 * reduction) with portable scalar fallbacks when __AVX2__ is not defined.
 */

#ifdef __linux__
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <sched.h>
#include <unistd.h>
#endif

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __AVX2__
#include <immintrin.h>
#endif

/*
 * Column-major row-equilibrated LU factorization with partial pivoting:
 *   a:    column-major matrix of leading dimension np (>= n), size np * n
 *   n:    matrix order
 *   np:   leading dimension (preferably 4*k with odd k >= n to avoid 4K aliasing)
 *   indx: 1-based pivot indices (Fortran convention, length n)
 *   d:    output +1.0 or -1.0 permutation sign
 *   vv:   caller-provided workspace of length >= n (zero heap allocations)
 * Returns 1 on success, 0 if matrix is singular.
 */
int radmc_ludcmp_avx2(double * __restrict a,
                      const int *n_p,
                      const int *np_p,
                      int * __restrict indx,
                      double * __restrict d_out,
                      double * __restrict vv)
{
    const int n  = *n_p;
    const int np = *np_p;
    const double TINY = 1.0e-20;
    double d = 1.0;

    if (n <= 0) {
        *d_out = 1.0;
        return 1;
    }

    const int n4 = ((n + 3) >> 2) << 2;
    const int n4_aligned = (n4 <= np);

    /* Zero unused padding rows n..n4-1 so trailing AVX2 loops are epilogue-free */
    if (n4_aligned && n4 > n) {
        for (int j = 0; j < n; ++j) {
            double *col = a + (size_t)j * (size_t)np;
            for (int i = n; i < n4; ++i) {
                col[i] = 0.0;
            }
        }
    }

    /* Row equilibration: vv[i] = max_j |a(i,j)| */
#ifdef __AVX2__
    const __m256d sign_mask = _mm256_set1_pd(-0.0);
    {
        int i = 0;
        const __m256d vzero = _mm256_setzero_pd();
        for (; i <= n - 4; i += 4) {
            _mm256_storeu_pd(vv + i, vzero);
        }
        for (; i < n; ++i) vv[i] = 0.0;
    }
    for (int j = 0; j < n; ++j) {
        const double *col = a + (size_t)j * (size_t)np;
        int i = 0;
        for (; i <= n - 4; i += 4) {
            __m256d v  = _mm256_loadu_pd(vv + i);
            __m256d av = _mm256_andnot_pd(sign_mask, _mm256_loadu_pd(col + i));
            _mm256_storeu_pd(vv + i, _mm256_max_pd(v, av));
        }
        for (; i < n; ++i) {
            double av = fabs(col[i]);
            if (av > vv[i]) vv[i] = av;
        }
    }
    {
        double vmin = vv[0];
        for (int i = 1; i < n; ++i) {
            if (vv[i] < vmin) vmin = vv[i];
        }
        if (vmin == 0.0) {
            *d_out = d;
            return 0;
        }
        const __m256d vone = _mm256_set1_pd(1.0);
        int i = 0;
        for (; i <= n - 4; i += 4) {
            __m256d v = _mm256_loadu_pd(vv + i);
            _mm256_storeu_pd(vv + i, _mm256_div_pd(vone, v));
        }
        for (; i < n; ++i) vv[i] = 1.0 / vv[i];
    }
#else
    for (int i = 0; i < n; ++i) vv[i] = 0.0;
    for (int j = 0; j < n; ++j) {
        const double *col = a + (size_t)j * (size_t)np;
        for (int i = 0; i < n; ++i) {
            double av = fabs(col[i]);
            if (av > vv[i]) vv[i] = av;
        }
    }
    for (int i = 0; i < n; ++i) {
        if (vv[i] == 0.0) {
            *d_out = d;
            return 0;
        }
        vv[i] = 1.0 / vv[i];
    }
#endif

    /* Right-looking panel LU factorization (panel width = 4) */
    for (int kb = 0; kb < n; kb += 4) {
        const int ke = (kb + 4 < n) ? (kb + 4) : n; /* exclusive upper bound */

        /* Panel columns kb .. ke-1 */
        for (int k = kb; k < ke; ++k) {
            double *ck = a + (size_t)k * (size_t)np;
            int imax = k;
            double aamax = vv[k] * fabs(ck[k]);
            int ii_piv = k + 1;
#ifdef __AVX2__
            __m256d vmax_p = _mm256_set1_pd(aamax);
            for (; ii_piv <= n - 4; ii_piv += 4) {
                __m256d d4 = _mm256_mul_pd(_mm256_loadu_pd(vv + ii_piv),
                                           _mm256_andnot_pd(sign_mask, _mm256_loadu_pd(ck + ii_piv)));
                int msk = _mm256_movemask_pd(_mm256_cmp_pd(d4, vmax_p, _CMP_GE_OQ));
                if (__builtin_expect(msk != 0, 0)) {
                    double tmp4[4];
                    _mm256_storeu_pd(tmp4, d4);
                    for (int t = 0; t < 4; ++t) {
                        if (tmp4[t] >= aamax) {
                            aamax = tmp4[t];
                            imax  = ii_piv + t;
                        }
                    }
                    vmax_p = _mm256_set1_pd(aamax);
                }
            }
#endif
            for (; ii_piv < n; ++ii_piv) {
                double dum = vv[ii_piv] * fabs(ck[ii_piv]);
                if (dum >= aamax) {
                    aamax = dum;
                    imax  = ii_piv;
                }
            }
            if (imax != k) {
                for (int j = 0; j < n; ++j) {
                    double *cj = a + (size_t)j * (size_t)np;
                    double tmp = cj[imax];
                    cj[imax]   = cj[k];
                    cj[k]      = tmp;
                }
                d = -d;
                vv[imax] = vv[k];
            }
            indx[k] = imax + 1; /* 1-based for Fortran lubksb compatibility */
            if (ck[k] == 0.0) ck[k] = TINY;

            if (k + 1 < n) {
                const double inv_piv = 1.0 / ck[k];
#ifdef __AVX2__
                const __m256d vinv = _mm256_set1_pd(inv_piv);
                int i = k + 1;
                for (; i <= n - 4; i += 4) {
                    __m256d x = _mm256_loadu_pd(ck + i);
                    _mm256_storeu_pd(ck + i, _mm256_mul_pd(x, vinv));
                }
                for (; i < n; ++i) ck[i] *= inv_piv;
#else
                for (int i = k + 1; i < n; ++i) ck[i] *= inv_piv;
#endif
                for (int j = k + 1; j < ke; ++j) {
                    double *cj = a + (size_t)j * (size_t)np;
                    const double akj = cj[k];
                    if (akj != 0.0) {
#ifdef __AVX2__
                        const __m256d vakj = _mm256_set1_pd(akj);
                        int ii = k + 1;
                        for (; ii <= n - 4; ii += 4) {
                            __m256d cval = _mm256_loadu_pd(cj + ii);
                            __m256d lval = _mm256_loadu_pd(ck + ii);
                            _mm256_storeu_pd(cj + ii, _mm256_fnmadd_pd(lval, vakj, cval));
                        }
                        for (; ii < n; ++ii) cj[ii] -= ck[ii] * akj;
#else
                        for (int ii = k + 1; ii < n; ++ii) cj[ii] -= ck[ii] * akj;
#endif
                    }
                }
            }
        }

        /* Trailing solve L11*U12 = A12 + rank-4 GEMM A22 -= L21*U12 */
        if (ke < n) {
            const double *p0 = a + (size_t)(kb + 0) * (size_t)np;
            const double *p1 = a + (size_t)(kb + 1) * (size_t)np;
            const double *p2 = a + (size_t)(kb + 2) * (size_t)np;
            const double *p3 = a + (size_t)(kb + 3) * (size_t)np;

            const double l10 = p0[kb + 1];
            const double l20 = p0[kb + 2], l21 = p1[kb + 2];
            const double l30 = p0[kb + 3], l31 = p1[kb + 3], l32 = p2[kb + 3];

            int j = ke;
#ifdef __AVX2__
            if (n4_aligned) {
                /* Zero-spill 8x2 (4 independent FMA chains) + 4x2 epilogue-free AVX2+FMA trailing GEMM */
                for (; j <= n - 2; j += 2) {
                    double *c0 = a + (size_t)(j + 0) * (size_t)np;
                    double *c1 = a + (size_t)(j + 1) * (size_t)np;

                    const double u0 = c0[kb + 0], v0 = c1[kb + 0];
                    const double u1 = c0[kb + 1] - l10 * u0;
                    const double v1 = c1[kb + 1] - l10 * v0;
                    c0[kb + 1] = u1; c1[kb + 1] = v1;

                    const double u2 = c0[kb + 2] - l20 * u0 - l21 * u1;
                    const double v2 = c1[kb + 2] - l20 * v0 - l21 * v1;
                    c0[kb + 2] = u2; c1[kb + 2] = v2;

                    const double u3 = c0[kb + 3] - l30 * u0 - l31 * u1 - l32 * u2;
                    const double v3 = c1[kb + 3] - l30 * v0 - l31 * v1 - l32 * v2;
                    c0[kb + 3] = u3; c1[kb + 3] = v3;

                    const __m256d vu0 = _mm256_set1_pd(u0), vv0 = _mm256_set1_pd(v0);
                    const __m256d vu1 = _mm256_set1_pd(u1), vv1 = _mm256_set1_pd(v1);
                    const __m256d vu2 = _mm256_set1_pd(u2), vv2 = _mm256_set1_pd(v2);
                    const __m256d vu3 = _mm256_set1_pd(u3), vv3 = _mm256_set1_pd(v3);

                    int i = ke;
                    for (; i <= n4 - 8; i += 8) {
                        __m256d la = _mm256_loadu_pd(p0 + i);
                        __m256d lb = _mm256_loadu_pd(p0 + i + 4);
                        __m256d r0a = _mm256_fnmadd_pd(la, vu0, _mm256_loadu_pd(c0 + i));
                        __m256d r1a = _mm256_fnmadd_pd(la, vv0, _mm256_loadu_pd(c1 + i));
                        __m256d r0b = _mm256_fnmadd_pd(lb, vu0, _mm256_loadu_pd(c0 + i + 4));
                        __m256d r1b = _mm256_fnmadd_pd(lb, vv0, _mm256_loadu_pd(c1 + i + 4));

                        la = _mm256_loadu_pd(p1 + i);
                        lb = _mm256_loadu_pd(p1 + i + 4);
                        r0a = _mm256_fnmadd_pd(la, vu1, r0a);
                        r1a = _mm256_fnmadd_pd(la, vv1, r1a);
                        r0b = _mm256_fnmadd_pd(lb, vu1, r0b);
                        r1b = _mm256_fnmadd_pd(lb, vv1, r1b);

                        la = _mm256_loadu_pd(p2 + i);
                        lb = _mm256_loadu_pd(p2 + i + 4);
                        r0a = _mm256_fnmadd_pd(la, vu2, r0a);
                        r1a = _mm256_fnmadd_pd(la, vv2, r1a);
                        r0b = _mm256_fnmadd_pd(lb, vu2, r0b);
                        r1b = _mm256_fnmadd_pd(lb, vv2, r1b);

                        la = _mm256_loadu_pd(p3 + i);
                        lb = _mm256_loadu_pd(p3 + i + 4);
                        r0a = _mm256_fnmadd_pd(la, vu3, r0a);
                        r1a = _mm256_fnmadd_pd(la, vv3, r1a);
                        r0b = _mm256_fnmadd_pd(lb, vu3, r0b);
                        r1b = _mm256_fnmadd_pd(lb, vv3, r1b);

                        _mm256_storeu_pd(c0 + i, r0a);
                        _mm256_storeu_pd(c1 + i, r1a);
                        _mm256_storeu_pd(c0 + i + 4, r0b);
                        _mm256_storeu_pd(c1 + i + 4, r1b);
                    }
                    if (i < n4) {
                        __m256d lv = _mm256_loadu_pd(p0 + i);
                        __m256d r0 = _mm256_fnmadd_pd(lv, vu0, _mm256_loadu_pd(c0 + i));
                        __m256d r1 = _mm256_fnmadd_pd(lv, vv0, _mm256_loadu_pd(c1 + i));

                        lv = _mm256_loadu_pd(p1 + i);
                        r0 = _mm256_fnmadd_pd(lv, vu1, r0);
                        r1 = _mm256_fnmadd_pd(lv, vv1, r1);

                        lv = _mm256_loadu_pd(p2 + i);
                        r0 = _mm256_fnmadd_pd(lv, vu2, r0);
                        r1 = _mm256_fnmadd_pd(lv, vv2, r1);

                        lv = _mm256_loadu_pd(p3 + i);
                        r0 = _mm256_fnmadd_pd(lv, vu3, r0);
                        r1 = _mm256_fnmadd_pd(lv, vv3, r1);

                        _mm256_storeu_pd(c0 + i, r0);
                        _mm256_storeu_pd(c1 + i, r1);
                    }
                }
                /* 1-column epilogue */
                if (j < n) {
                    double *c0 = a + (size_t)j * (size_t)np;
                    const double u0 = c0[kb + 0];
                    const double u1 = c0[kb + 1] - l10 * u0;
                    c0[kb + 1] = u1;
                    const double u2 = c0[kb + 2] - l20 * u0 - l21 * u1;
                    c0[kb + 2] = u2;
                    const double u3 = c0[kb + 3] - l30 * u0 - l31 * u1 - l32 * u2;
                    c0[kb + 3] = u3;

                    const __m256d vu0 = _mm256_set1_pd(u0), vu1 = _mm256_set1_pd(u1);
                    const __m256d vu2 = _mm256_set1_pd(u2), vu3 = _mm256_set1_pd(u3);

                    for (int i = ke; i < n4; i += 4) {
                        __m256d r0 = _mm256_loadu_pd(c0 + i);
                        r0 = _mm256_fnmadd_pd(_mm256_loadu_pd(p0 + i), vu0, r0);
                        r0 = _mm256_fnmadd_pd(_mm256_loadu_pd(p1 + i), vu1, r0);
                        r0 = _mm256_fnmadd_pd(_mm256_loadu_pd(p2 + i), vu2, r0);
                        r0 = _mm256_fnmadd_pd(_mm256_loadu_pd(p3 + i), vu3, r0);
                        _mm256_storeu_pd(c0 + i, r0);
                    }
                }
            } else
#endif
            {
                /* General fallback when np < n4 or non-AVX2 */
                for (; j <= n - 2; j += 2) {
                    double *c0 = a + (size_t)(j + 0) * (size_t)np;
                    double *c1 = a + (size_t)(j + 1) * (size_t)np;
                    const double u0 = c0[kb + 0], v0 = c1[kb + 0];
                    const double u1 = c0[kb + 1] - l10 * u0;
                    const double v1 = c1[kb + 1] - l10 * v0;
                    c0[kb + 1] = u1; c1[kb + 1] = v1;
                    const double u2 = c0[kb + 2] - l20 * u0 - l21 * u1;
                    const double v2 = c1[kb + 2] - l20 * v0 - l21 * v1;
                    c0[kb + 2] = u2; c1[kb + 2] = v2;
                    const double u3 = c0[kb + 3] - l30 * u0 - l31 * u1 - l32 * u2;
                    const double v3 = c1[kb + 3] - l30 * v0 - l31 * v1 - l32 * v2;
                    c0[kb + 3] = u3; c1[kb + 3] = v3;
                    for (int i = ke; i < n; ++i) {
                        const double a0 = p0[i], a1 = p1[i], a2 = p2[i], a3 = p3[i];
                        c0[i] = c0[i] - a0 * u0 - a1 * u1 - a2 * u2 - a3 * u3;
                        c1[i] = c1[i] - a0 * v0 - a1 * v1 - a2 * v2 - a3 * v3;
                    }
                }
                if (j < n) {
                    double *c0 = a + (size_t)j * (size_t)np;
                    const double u0 = c0[kb + 0];
                    const double u1 = c0[kb + 1] - l10 * u0;
                    c0[kb + 1] = u1;
                    const double u2 = c0[kb + 2] - l20 * u0 - l21 * u1;
                    c0[kb + 2] = u2;
                    const double u3 = c0[kb + 3] - l30 * u0 - l31 * u1 - l32 * u2;
                    c0[kb + 3] = u3;
                    for (int i = ke; i < n; ++i) {
                        c0[i] = c0[i] - p0[i] * u0 - p1[i] * u1 - p2[i] * u2 - p3[i] * u3;
                    }
                }
            }
        }
    }

    *d_out = d;
    return 1;
}

/*
 * Column-major forward/back substitution matching radmc_ludcmp_avx2:
 *   4-column AVX2+FMA forward & backward updates with single-vector 4-reciprocal division.
 */
void radmc_lubksb_avx2(const double * __restrict a,
                       const int *n_p,
                       const int *np_p,
                       const int * __restrict indx,
                       double * __restrict b)
{
    const int n  = *n_p;
    const int np = *np_p;

    /* Apply row permutations P * b (indx is 1-based) */
    for (int i = 0; i < n; ++i) {
        const int ll = indx[i] - 1;
        if (ll != i) {
            double tmp = b[i];
            b[i]  = b[ll];
            b[ll] = tmp;
        }
    }

    /* Forward substitution L * y = P * b (skip leading zeros) */
    int j = 0;
    while (j < n && b[j] == 0.0) ++j;

    while (j <= n - 4) {
        const double *c0 = a + (size_t)(j + 0) * (size_t)np;
        const double *c1 = a + (size_t)(j + 1) * (size_t)np;
        const double *c2 = a + (size_t)(j + 2) * (size_t)np;
        const double *c3 = a + (size_t)(j + 3) * (size_t)np;

        const double b0 = b[j];
        const double b1 = b[j + 1] - c0[j + 1] * b0;
        b[j + 1] = b1;
        const double b2 = b[j + 2] - c0[j + 2] * b0 - c1[j + 2] * b1;
        b[j + 2] = b2;
        const double b3 = b[j + 3] - c0[j + 3] * b0 - c1[j + 3] * b1 - c2[j + 3] * b2;
        b[j + 3] = b3;

        int i = j + 4;
#ifdef __AVX2__
        const __m256d vb0 = _mm256_set1_pd(b0);
        const __m256d vb1 = _mm256_set1_pd(b1);
        const __m256d vb2 = _mm256_set1_pd(b2);
        const __m256d vb3 = _mm256_set1_pd(b3);
        for (; i <= n - 4; i += 4) {
            __m256d r = _mm256_loadu_pd(b + i);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c0 + i), vb0, r);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c1 + i), vb1, r);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c2 + i), vb2, r);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c3 + i), vb3, r);
            _mm256_storeu_pd(b + i, r);
        }
#endif
        for (; i < n; ++i) {
            b[i] = b[i] - c0[i] * b0 - c1[i] * b1 - c2[i] * b2 - c3[i] * b3;
        }
        j += 4;
    }
    while (j < n - 1) {
        const double b0 = b[j];
        if (b0 != 0.0) {
            const double *c0 = a + (size_t)j * (size_t)np;
            for (int i = j + 1; i < n; ++i) b[i] -= c0[i] * b0;
        }
        ++j;
    }

    /* Back substitution U * x = y (4-column unrolled with SIMD 4-way diagonal reciprocals) */
    j = n - 1;
    while (j >= 3) {
        const double *c0 = a + (size_t)(j - 0) * (size_t)np;
        const double *c1 = a + (size_t)(j - 1) * (size_t)np;
        const double *c2 = a + (size_t)(j - 2) * (size_t)np;
        const double *c3 = a + (size_t)(j - 3) * (size_t)np;

#ifdef __AVX2__
        __m256d vdiag = _mm256_set_pd(c3[j - 3], c2[j - 2], c1[j - 1], c0[j]);
        __m256d vinv  = _mm256_div_pd(_mm256_set1_pd(1.0), vdiag);
        double invd[4];
        _mm256_storeu_pd(invd, vinv);
        const double d0 = invd[0], d1 = invd[1], d2 = invd[2], d3 = invd[3];
#else
        const double d0 = 1.0 / c0[j];
        const double d1 = 1.0 / c1[j - 1];
        const double d2 = 1.0 / c2[j - 2];
        const double d3 = 1.0 / c3[j - 3];
#endif

        const double b0 = b[j] * d0;
        b[j] = b0;
        const double b1 = (b[j - 1] - c0[j - 1] * b0) * d1;
        b[j - 1] = b1;
        const double b2 = (b[j - 2] - c0[j - 2] * b0 - c1[j - 2] * b1) * d2;
        b[j - 2] = b2;
        const double b3 = (b[j - 3] - c0[j - 3] * b0 - c1[j - 3] * b1 - c2[j - 3] * b2) * d3;
        b[j - 3] = b3;

        const int imax = j - 3;
        int i = 0;
#ifdef __AVX2__
        const __m256d vb0 = _mm256_set1_pd(b0);
        const __m256d vb1 = _mm256_set1_pd(b1);
        const __m256d vb2 = _mm256_set1_pd(b2);
        const __m256d vb3 = _mm256_set1_pd(b3);
        for (; i <= imax - 4; i += 4) {
            __m256d r = _mm256_loadu_pd(b + i);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c0 + i), vb0, r);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c1 + i), vb1, r);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c2 + i), vb2, r);
            r = _mm256_fnmadd_pd(_mm256_loadu_pd(c3 + i), vb3, r);
            _mm256_storeu_pd(b + i, r);
        }
#endif
        for (; i < imax; ++i) {
            b[i] = b[i] - c0[i] * b0 - c1[i] * b1 - c2[i] * b2 - c3[i] * b3;
        }
        j -= 4;
    }
    while (j >= 0) {
        const double *c0 = a + (size_t)j * (size_t)np;
        const double b0 = b[j] / c0[j];
        b[j] = b0;
        if (b0 != 0.0) {
            for (int i = 0; i < j; ++i) b[i] -= c0[i] * b0;
        }
        --j;
    }
}

/*
 * Fused zero-buffer AVX2 kernel for 2D axisymmetric anisotropic polarized scattering
 * accumulation (exact IEEE-754 equivalent of Pass A1 + A2 + B1 + B2 in
 * polarization_randomorient_scatsource_2daniso).
 *
 * mode flags:
 *   is_pol == 1, z_stride == 4: polarized, no Z34/V0, pre-combined (zc4, dzc4)
 *   is_pol == 1, z_stride == 6: polarized, no Z34/V0, single-species zmat(6, nmu)
 *   is_pol == 0, z_stride == 2: unpolarized, pre-combined (zc2, dzc2) already scaled by E0
 *   is_pol == 0, z_stride == 6: unpolarized, single-species zmat(6, nmu)
 *
 * Returns 0 on full completion, or (id_collinear + 1) if a collinear lane (slen < 1e-14)
 * was encountered so the caller can run the exact rare collinear fixup for the block.
 */
static inline void pol2d_collinear_lane(
    double ck, double sk, int is_pol,
    const double * __restrict n0, const double * __restrict s0, const double * __restrict t0,
    const double * __restrict so, const double * __restrict to,
    double Q0, double U0,
    double *c2o_out, double *s2o_out, double *qin_out, double *uin_out)
{
    double nx = n0[0] * ck - n0[1] * sk;
    double ny = n0[0] * sk + n0[1] * ck;
    double nz = n0[2];
    double sv0, sv1, sv2;
    /* Exact match to polarization_make_s_vector(nvec, svec) */
    if (fabs(nx) > 0.5) {
        sv0 = -nz;
        sv1 =  0.0;
        sv2 =  nx;
    } else {
        sv0 =  0.0;
        sv1 =  nz;
        sv2 = -ny;
    }
    {
        double rr = 1.0 / sqrt(sv0 * sv0 + sv1 * sv1 + sv2 * sv2);
        sv0 *= rr;
        sv1 *= rr;
        sv2 *= rr;
    }
    if (is_pol) {
        double skx = s0[0] * ck - s0[1] * sk;
        double sky = s0[0] * sk + s0[1] * ck;
        double tkx = t0[0] * ck - t0[1] * sk;
        double tky = t0[0] * sk + t0[1] * ck;
        double ca  = sv0 * skx + sv1 * sky + sv2 * s0[2];
        double sa  = sv0 * tkx + sv1 * tky + sv2 * t0[2];
        double c2  = ca * ca - sa * sa;
        double s2  = 2.0 * sa * ca;
        *qin_out =  Q0 * c2 + U0 * s2;
        *uin_out = -Q0 * s2 + U0 * c2;
    }
    double ca = sv0 * so[0] + sv1 * so[1] + sv2 * so[2];
    double sa = sv0 * to[0] + sv1 * to[1] + sv2 * to[2];
    *c2o_out = ca * ca - sa * sa;
    *s2o_out = 2.0 * sa * ca;
}

#ifdef __AVX2__
static inline void pol2d_passb_pol_zc4(
    int nb, int nmu_m2, int add_mode, int single_step,
    double E0,
    const double * __restrict mu, const int * __restrict ibin,
    const double * __restrict qin, const double * __restrict uin,
    const double * __restrict c2o, const double * __restrict s2o,
    const int * __restrict lut, const double * __restrict mui, const double * __restrict invd,
    const double * __restrict zc4, const double * __restrict dzc4,
    double * __restrict dst)
{
    const __m128d vE0 = _mm_set1_pd(E0);
    if (add_mode && single_step) {
        for (int k = 0; k < nb; ++k) {
            int jlo = lut[ibin[k]] - 1;
            const double mv = mu[k];
            jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
            double eps = (mv - mui[jlo]) * invd[jlo];
            if (eps < 0.0) eps = 0.0;
            else if (eps > 1.0) eps = 1.0;

            __m256d z4 = _mm256_fmadd_pd(_mm256_set1_pd(eps),
                                         _mm256_loadu_pd(dzc4 + (size_t)jlo * 4),
                                         _mm256_loadu_pd(zc4  + (size_t)jlo * 4));
            __m128d zlo = _mm256_castpd256_pd128(z4);      /* [z11, z12] */
            __m128d zhi = _mm256_extractf128_pd(z4, 1);    /* [z22, z33] */
            __m128d zq  = _mm_shuffle_pd(zlo, zhi, 1);     /* [z12, z22] */
            __m128d s1q = _mm_fmadd_pd(zq, _mm_set1_pd(qin[k]), _mm_mul_pd(zlo, vE0));
            const double s1 = _mm_cvtsd_f64(s1q);
            const double sq = _mm_cvtsd_f64(_mm_unpackhi_pd(s1q, s1q));
            const double su = _mm_cvtsd_f64(_mm_unpackhi_pd(zhi, zhi)) * uin[k];
            const double c2 = c2o[k], s2 = s2o[k];
            double *dptr = dst + (size_t)k * 4;
            dptr[0] += s1;
            dptr[1] +=  sq * c2 + su * s2;
            dptr[2] += -sq * s2 + su * c2;
        }
        return;
    }
    for (int k = 0; k < nb; ++k) {
        int jlo = lut[ibin[k]] - 1;
        const double mv = mu[k];
        if (single_step) jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
        else             while (jlo < nmu_m2 && mv < mui[jlo + 1]) ++jlo;
        double eps = (mv - mui[jlo]) * invd[jlo];
        if (eps < 0.0) eps = 0.0;
        else if (eps > 1.0) eps = 1.0;

        __m256d z4 = _mm256_fmadd_pd(_mm256_set1_pd(eps),
                                     _mm256_loadu_pd(dzc4 + (size_t)jlo * 4),
                                     _mm256_loadu_pd(zc4  + (size_t)jlo * 4));
        __m128d zlo = _mm256_castpd256_pd128(z4);
        __m128d zhi = _mm256_extractf128_pd(z4, 1);
        __m128d zq  = _mm_shuffle_pd(zlo, zhi, 1);
        __m128d s1q = _mm_fmadd_pd(zq, _mm_set1_pd(qin[k]), _mm_mul_pd(zlo, vE0));
        const double s1 = _mm_cvtsd_f64(s1q);
        const double sq = _mm_cvtsd_f64(_mm_unpackhi_pd(s1q, s1q));
        const double su = _mm_cvtsd_f64(_mm_unpackhi_pd(zhi, zhi)) * uin[k];
        const double c2 = c2o[k], s2 = s2o[k];
        double *dptr = dst + (size_t)k * 4;
        if (add_mode) {
            dptr[0] += s1; dptr[1] += sq * c2 + su * s2; dptr[2] += -sq * s2 + su * c2;
        } else {
            dptr[0]  = s1; dptr[1]  = sq * c2 + su * s2; dptr[2]  = -sq * s2 + su * c2; dptr[3] = 0.0;
        }
    }
}

static inline void pol2d_passb_pol_z6(
    int nb, int nmu_m2, int add_mode, int single_step,
    double E0,
    const double * __restrict mu, const int * __restrict ibin,
    const double * __restrict qin, const double * __restrict uin,
    const double * __restrict c2o, const double * __restrict s2o,
    const int * __restrict lut, const double * __restrict mui, const double * __restrict invd,
    const double * __restrict zmat,
    double * __restrict dst)
{
    const __m128d vE0 = _mm_set1_pd(E0);
    if (add_mode && single_step) {
        for (int k = 0; k < nb; ++k) {
            int jlo = lut[ibin[k]] - 1;
            const double mv = mu[k];
            jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
            double eps = (mv - mui[jlo]) * invd[jlo];
            if (eps < 0.0) eps = 0.0;
            else if (eps > 1.0) eps = 1.0;

            __m256d z4 = _mm256_fmadd_pd(_mm256_set1_pd(eps),
                                         _mm256_loadu_pd(zmat + (size_t)(jlo + 1) * 6),
                                         _mm256_mul_pd(_mm256_set1_pd(1.0 - eps),
                                                       _mm256_loadu_pd(zmat + (size_t)jlo * 6)));
            __m128d zlo = _mm256_castpd256_pd128(z4);
            __m128d zhi = _mm256_extractf128_pd(z4, 1);
            __m128d zq  = _mm_shuffle_pd(zlo, zhi, 1);
            __m128d s1q = _mm_fmadd_pd(zq, _mm_set1_pd(qin[k]), _mm_mul_pd(zlo, vE0));
            const double s1 = _mm_cvtsd_f64(s1q);
            const double sq = _mm_cvtsd_f64(_mm_unpackhi_pd(s1q, s1q));
            const double su = _mm_cvtsd_f64(_mm_unpackhi_pd(zhi, zhi)) * uin[k];
            const double c2 = c2o[k], s2 = s2o[k];
            double *dptr = dst + (size_t)k * 4;
            dptr[0] += s1;
            dptr[1] +=  sq * c2 + su * s2;
            dptr[2] += -sq * s2 + su * c2;
        }
        return;
    }
    for (int k = 0; k < nb; ++k) {
        int jlo = lut[ibin[k]] - 1;
        const double mv = mu[k];
        if (single_step) jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
        else             while (jlo < nmu_m2 && mv < mui[jlo + 1]) ++jlo;
        double eps = (mv - mui[jlo]) * invd[jlo];
        if (eps < 0.0) eps = 0.0;
        else if (eps > 1.0) eps = 1.0;

        __m256d z4 = _mm256_fmadd_pd(_mm256_set1_pd(eps),
                                     _mm256_loadu_pd(zmat + (size_t)(jlo + 1) * 6),
                                     _mm256_mul_pd(_mm256_set1_pd(1.0 - eps),
                                                   _mm256_loadu_pd(zmat + (size_t)jlo * 6)));
        __m128d zlo = _mm256_castpd256_pd128(z4);
        __m128d zhi = _mm256_extractf128_pd(z4, 1);
        __m128d zq  = _mm_shuffle_pd(zlo, zhi, 1);
        __m128d s1q = _mm_fmadd_pd(zq, _mm_set1_pd(qin[k]), _mm_mul_pd(zlo, vE0));
        const double s1 = _mm_cvtsd_f64(s1q);
        const double sq = _mm_cvtsd_f64(_mm_unpackhi_pd(s1q, s1q));
        const double su = _mm_cvtsd_f64(_mm_unpackhi_pd(zhi, zhi)) * uin[k];
        const double c2 = c2o[k], s2 = s2o[k];
        double *dptr = dst + (size_t)k * 4;
        if (add_mode) {
            dptr[0] += s1; dptr[1] += sq * c2 + su * s2; dptr[2] += -sq * s2 + su * c2;
        } else {
            dptr[0]  = s1; dptr[1]  = sq * c2 + su * s2; dptr[2]  = -sq * s2 + su * c2; dptr[3] = 0.0;
        }
    }
}

static inline void pol2d_passb_unpol(
    int nb, int nmu_m2, int add_mode, int single_step, int z_stride,
    double E0,
    const double * __restrict mu, const int * __restrict ibin,
    const double * __restrict c2o, const double * __restrict s2o,
    const int * __restrict lut, const double * __restrict mui, const double * __restrict invd,
    const double * __restrict za, const double * __restrict zb,
    double * __restrict dst)
{
    if (z_stride == 2 && add_mode && single_step) {
        for (int k = 0; k < nb; ++k) {
            int jlo = lut[ibin[k]] - 1;
            const double mv = mu[k];
            jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
            double eps = (mv - mui[jlo]) * invd[jlo];
            if (eps < 0.0) eps = 0.0;
            else if (eps > 1.0) eps = 1.0;
            __m128d z2 = _mm_fmadd_pd(_mm_set1_pd(eps),
                                      _mm_loadu_pd(zb + (size_t)jlo * 2),
                                      _mm_loadu_pd(za + (size_t)jlo * 2));
            const double s1 = _mm_cvtsd_f64(z2);
            const double sq = _mm_cvtsd_f64(_mm_unpackhi_pd(z2, z2));
            double *dptr = dst + (size_t)k * 4;
            dptr[0] += s1;
            dptr[1] +=  sq * c2o[k];
            dptr[2] += -sq * s2o[k];
        }
        return;
    }
    if (z_stride == 6 && add_mode && single_step) {
        const __m128d vE0 = _mm_set1_pd(E0);
        for (int k = 0; k < nb; ++k) {
            int jlo = lut[ibin[k]] - 1;
            const double mv = mu[k];
            jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
            double eps = (mv - mui[jlo]) * invd[jlo];
            if (eps < 0.0) eps = 0.0;
            else if (eps > 1.0) eps = 1.0;
            __m128d z2 = _mm_mul_pd(vE0,
                                    _mm_fmadd_pd(_mm_set1_pd(eps),
                                                 _mm_loadu_pd(za + (size_t)(jlo + 1) * 6),
                                                 _mm_mul_pd(_mm_set1_pd(1.0 - eps),
                                                            _mm_loadu_pd(za + (size_t)jlo * 6))));
            const double s1 = _mm_cvtsd_f64(z2);
            const double sq = _mm_cvtsd_f64(_mm_unpackhi_pd(z2, z2));
            double *dptr = dst + (size_t)k * 4;
            dptr[0] += s1;
            dptr[1] +=  sq * c2o[k];
            dptr[2] += -sq * s2o[k];
        }
        return;
    }
    for (int k = 0; k < nb; ++k) {
        int jlo = lut[ibin[k]] - 1;
        const double mv = mu[k];
        if (single_step) jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
        else             while (jlo < nmu_m2 && mv < mui[jlo + 1]) ++jlo;
        double eps = (mv - mui[jlo]) * invd[jlo];
        if (eps < 0.0) eps = 0.0;
        else if (eps > 1.0) eps = 1.0;
        double s1, sq;
        if (z_stride == 2) {
            const double *z0 = za + (size_t)jlo * 2;
            const double *dz = zb + (size_t)jlo * 2;
            s1 = z0[0] + eps * dz[0];
            sq = z0[1] + eps * dz[1];
        } else {
            const double eps1 = 1.0 - eps;
            const double *z0 = za + (size_t)jlo * 6;
            const double *z1 = za + (size_t)(jlo + 1) * 6;
            s1 = (eps1 * z0[0] + eps * z1[0]) * E0;
            sq = (eps1 * z0[1] + eps * z1[1]) * E0;
        }
        double *dptr = dst + (size_t)k * 4;
        if (add_mode) { dptr[0] += s1; dptr[1] += sq * c2o[k]; dptr[2] += -sq * s2o[k]; }
        else          { dptr[0]  = s1; dptr[1]  = sq * c2o[k]; dptr[2]  = -sq * s2o[k]; dptr[3] = 0.0; }
    }
}
#endif

void radmc_pol2d_accum_avx2(
    const int *nrdirs_p, const int *nmu_p,
    const int *is_pol_p, const int *add_mode_p,
    const int *z_stride_p, const int *single_step_p,
    const double * __restrict cosp, const double * __restrict sinp,
    const double * __restrict proj,     /* 15 projection coeffs: mu(3), uo(3), vo(3), ua(3), va(3) */
    const double * __restrict stokes0,  /* E0, Q0, U0 */
    const double * __restrict col_vecs, /* n0(3), s0(3), t0(3), so(3), to(3) for rare collinear fixup */
    const int * __restrict lut,         /* pol_mu_lut(0:16384), 1-based Fortran indices */
    const double * __restrict mui,      /* scat_mui_grid(1:nmu) */
    const double * __restrict invd,     /* pol_mu_invd(1:nmu-1) */
    const double * __restrict za,       /* zc4 / zc2 / zmat */
    const double * __restrict zb,       /* dzc4 / dzc2 (unused when z_stride == 6) */
    double * __restrict dst)            /* dst_buf(4, nrdirs) */
{
    const int nrdirs      = *nrdirs_p;
    const int nmu         = *nmu_p;
    const int is_pol      = *is_pol_p;
    const int add_mode    = *add_mode_p;
    const int z_stride    = *z_stride_p;
    const int single_step = *single_step_p;
    const int nmu_m2      = nmu - 2;

    const double mu_a = proj[0],  mu_c = proj[1],  mu_d = proj[2];
    const double uo_a = proj[3],  uo_c = proj[4],  uo_d = proj[5];
    const double vo_a = proj[6],  vo_c = proj[7],  vo_d = proj[8];
    const double ua_a = proj[9],  ua_c = proj[10], ua_d = proj[11];
    const double va_a = proj[12], va_c = proj[13], va_d = proj[14];
    const double E0 = stokes0[0], Q0 = stokes0[1], U0 = stokes0[2];

    const double *n0 = col_vecs + 0;
    const double *s0 = col_vecs + 3;
    const double *t0 = col_vecs + 6;
    const double *so = col_vecs + 9;
    const double *to = col_vecs + 12;

#ifdef __AVX2__
    enum { BMAX = 128 };
    double mu_b[BMAX], invs_b[BMAX], c2o_b[BMAX], s2o_b[BMAX], qin_b[BMAX], uin_b[BMAX];
    int ibin_b[BMAX];

    for (int i0 = 0; i0 < nrdirs; i0 += BMAX) {
        const int nb = (i0 + BMAX <= nrdirs) ? BMAX : (nrdirs - i0);
        const double *cp = cosp + i0;
        const double *sp = sinp + i0;
        int any_col = 0;

        /* Pass A1: 9 live YMM constants -> zero stack spills */
        {
            const __m256d v_mu_a = _mm256_set1_pd(mu_a), v_mu_c = _mm256_set1_pd(mu_c), v_mu_d = _mm256_set1_pd(mu_d);
            const __m256d v_uo_a = _mm256_set1_pd(uo_a), v_uo_c = _mm256_set1_pd(uo_c), v_uo_d = _mm256_set1_pd(uo_d);
            const __m256d v_vo_a = _mm256_set1_pd(vo_a), v_vo_c = _mm256_set1_pd(vo_c), v_vo_d = _mm256_set1_pd(vo_d);
            const __m256d v_p1   = _mm256_set1_pd(1.0);
            const __m256d v_m1   = _mm256_set1_pd(-1.0);
            const __m256d v_sc   = _mm256_set1_pd(8192.0);
            int k = 0;
            for (; k <= nb - 4; k += 4) {
                __m256d ck = _mm256_loadu_pd(cp + k);
                __m256d sk = _mm256_loadu_pd(sp + k);
                __m256d mu = _mm256_fmadd_pd(v_mu_a, ck, _mm256_fmadd_pd(v_mu_c, sk, v_mu_d));
                mu = _mm256_max_pd(v_m1, _mm256_min_pd(v_p1, mu));
                _mm256_storeu_pd(mu_b + k, mu);
                __m128i ib4 = _mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_sub_pd(v_p1, mu), v_sc));
                ib4 = _mm_max_epi32(_mm_setzero_si128(), _mm_min_epi32(_mm_set1_epi32(16384), ib4));
                _mm_storeu_si128((__m128i *)(ibin_b + k), ib4);

                __m256d uo = _mm256_fmadd_pd(v_uo_a, ck, _mm256_fmadd_pd(v_uo_c, sk, v_uo_d));
                __m256d vo = _mm256_fmadd_pd(v_vo_a, ck, _mm256_fmadd_pd(v_vo_c, sk, v_vo_d));
                __m256d uo2 = _mm256_mul_pd(uo, uo);
                __m256d vo2 = _mm256_mul_pd(vo, vo);
                __m256d slen = _mm256_add_pd(uo2, vo2);
                any_col |= _mm256_movemask_pd(_mm256_cmp_pd(slen, _mm256_set1_pd(1.0e-14), _CMP_LT_OQ));
                __m256d invs = _mm256_div_pd(v_p1, _mm256_max_pd(slen, _mm256_set1_pd(1.0e-30)));
                _mm256_storeu_pd(invs_b + k, invs);
                _mm256_storeu_pd(c2o_b + k, _mm256_mul_pd(_mm256_sub_pd(uo2, vo2), invs));
                _mm256_storeu_pd(s2o_b + k, _mm256_mul_pd(_mm256_add_pd(uo, uo), _mm256_mul_pd(vo, invs)));
            }
            for (; k < nb; ++k) {
                const double ck = cp[k], sk = sp[k];
                double mv = mu_a * ck + mu_c * sk + mu_d;
                if (mv < -1.0) mv = -1.0; else if (mv > 1.0) mv = 1.0;
                mu_b[k] = mv;
                int ib = (int)((1.0 - mv) * 8192.0);
                if (ib < 0) ib = 0; else if (ib > 16384) ib = 16384;
                ibin_b[k] = ib;
                const double uo = uo_a * ck + uo_c * sk + uo_d;
                const double vo = vo_a * ck + vo_c * sk + vo_d;
                const double slen = uo * uo + vo * vo;
                if (slen < 1.0e-14) any_col = 1;
                const double invs = 1.0 / (slen > 1.0e-30 ? slen : 1.0e-30);
                invs_b[k] = invs;
                c2o_b[k]  = (uo * uo - vo * vo) * invs;
                s2o_b[k]  = (2.0 * uo * vo) * invs;
            }
        }

        /* Pass A2: incoming Stokes rotation (8 live YMM constants, division-free -> zero spills) */
        if (is_pol) {
            const __m256d v_ua_a = _mm256_set1_pd(ua_a), v_ua_c = _mm256_set1_pd(ua_c), v_ua_d = _mm256_set1_pd(ua_d);
            const __m256d v_va_a = _mm256_set1_pd(va_a), v_va_c = _mm256_set1_pd(va_c), v_va_d = _mm256_set1_pd(va_d);
            const __m256d v_Q0   = _mm256_set1_pd(Q0),   v_U0   = _mm256_set1_pd(U0);
            int k = 0;
            for (; k <= nb - 4; k += 4) {
                __m256d ck   = _mm256_loadu_pd(cp + k);
                __m256d sk   = _mm256_loadu_pd(sp + k);
                __m256d ua   = _mm256_fmadd_pd(v_ua_a, ck, _mm256_fmadd_pd(v_ua_c, sk, v_ua_d));
                __m256d va   = _mm256_fmadd_pd(v_va_a, ck, _mm256_fmadd_pd(v_va_c, sk, v_va_d));
                __m256d invs = _mm256_loadu_pd(invs_b + k);
                __m256d c2   = _mm256_mul_pd(_mm256_fmsub_pd(ua, ua, _mm256_mul_pd(va, va)), invs);
                __m256d s2   = _mm256_mul_pd(_mm256_add_pd(ua, ua), _mm256_mul_pd(va, invs));
                _mm256_storeu_pd(qin_b + k, _mm256_fmadd_pd(v_Q0, c2, _mm256_mul_pd(v_U0, s2)));
                _mm256_storeu_pd(uin_b + k, _mm256_fnmadd_pd(v_Q0, s2, _mm256_mul_pd(v_U0, c2)));
            }
            for (; k < nb; ++k) {
                const double ck = cp[k], sk = sp[k];
                const double ua = ua_a * ck + ua_c * sk + ua_d;
                const double va = va_a * ck + va_c * sk + va_d;
                const double invs = invs_b[k];
                const double c2 = (ua * ua - va * va) * invs;
                const double s2 = (2.0 * ua * va) * invs;
                qin_b[k] =  Q0 * c2 + U0 * s2;
                uin_b[k] = -Q0 * s2 + U0 * c2;
            }
        }

        if (__builtin_expect(any_col != 0, 0)) {
            for (int k = 0; k < nb; ++k) {
                const double uo = uo_a * cp[k] + uo_c * sp[k] + uo_d;
                const double vo = vo_a * cp[k] + vo_c * sp[k] + vo_d;
                if (uo * uo + vo * vo < 1.0e-14) {
                    pol2d_collinear_lane(cp[k], sp[k], is_pol, n0, s0, t0, so, to, Q0, U0,
                                         &c2o_b[k], &s2o_b[k], &qin_b[k], &uin_b[k]);
                }
            }
        }

        /* Fused register-only Pass B1 + B2 */
        double *dst_blk = dst + (size_t)i0 * 4;
        if (is_pol) {
            if (z_stride == 4) {
                pol2d_passb_pol_zc4(nb, nmu_m2, add_mode, single_step, E0,
                                    mu_b, ibin_b, qin_b, uin_b, c2o_b, s2o_b,
                                    lut, mui, invd, za, zb, dst_blk);
            } else {
                pol2d_passb_pol_z6(nb, nmu_m2, add_mode, single_step, E0,
                                   mu_b, ibin_b, qin_b, uin_b, c2o_b, s2o_b,
                                   lut, mui, invd, za, dst_blk);
            }
        } else {
            pol2d_passb_unpol(nb, nmu_m2, add_mode, single_step, z_stride, E0,
                              mu_b, ibin_b, c2o_b, s2o_b,
                              lut, mui, invd, za, zb, dst_blk);
        }
    }
    return;
#endif

    /* Portable non-AVX2 scalar fallback */
    for (int id = 0; id < nrdirs; ++id) {
        const double ck = cosp[id], sk = sinp[id];
        double mv = mu_a * ck + mu_c * sk + mu_d;
        if (mv < -1.0) mv = -1.0; else if (mv > 1.0) mv = 1.0;
        const double uo = uo_a * ck + uo_c * sk + uo_d;
        const double vo = vo_a * ck + vo_c * sk + vo_d;
        const double slen = uo * uo + vo * vo;
        double c2o, s2o, qin = 0.0, uin = 0.0;
        if (slen >= 1.0e-14) {
            const double invs = 1.0 / slen;
            c2o = (uo * uo - vo * vo) * invs;
            s2o = (2.0 * uo * vo) * invs;
            if (is_pol) {
                const double ua = ua_a * ck + ua_c * sk + ua_d;
                const double va = va_a * ck + va_c * sk + va_d;
                const double c2 = (ua * ua - va * va) * invs;
                const double s2 = (2.0 * ua * va) * invs;
                qin =  Q0 * c2 + U0 * s2;
                uin = -Q0 * s2 + U0 * c2;
            }
        } else {
            pol2d_collinear_lane(ck, sk, is_pol, n0, s0, t0, so, to, Q0, U0,
                                 &c2o, &s2o, &qin, &uin);
        }
        int ib = (int)((1.0 - mv) * 8192.0);
        if (ib < 0) ib = 0; else if (ib > 16384) ib = 16384;
        int jlo = lut[ib] - 1;
        if (single_step) jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
        else             while (jlo < nmu_m2 && mv < mui[jlo + 1]) ++jlo;
        double eps = (mv - mui[jlo]) * invd[jlo];
        if (eps < 0.0) eps = 0.0; else if (eps > 1.0) eps = 1.0;
        double *dptr = dst + (size_t)id * 4;
        if (is_pol) {
            double z11, z12, z22, z33;
            if (z_stride == 4) {
                const double *z0 = za + (size_t)jlo * 4;
                const double *dz = zb + (size_t)jlo * 4;
                z11 = z0[0] + eps * dz[0]; z12 = z0[1] + eps * dz[1];
                z22 = z0[2] + eps * dz[2]; z33 = z0[3] + eps * dz[3];
            } else {
                const double eps1 = 1.0 - eps;
                const double *z0 = za + (size_t)jlo * 6;
                const double *z1 = za + (size_t)(jlo + 1) * 6;
                z11 = eps1 * z0[0] + eps * z1[0]; z12 = eps1 * z0[1] + eps * z1[1];
                z22 = eps1 * z0[2] + eps * z1[2]; z33 = eps1 * z0[3] + eps * z1[3];
            }
            const double s1 = z11 * E0 + z12 * qin;
            const double sq = z12 * E0 + z22 * qin;
            const double su = z33 * uin;
            const double oq =  sq * c2o + su * s2o;
            const double ou = -sq * s2o + su * c2o;
            if (add_mode) { dptr[0] += s1; dptr[1] += oq; dptr[2] += ou; }
            else          { dptr[0]  = s1; dptr[1]  = oq; dptr[2]  = ou; dptr[3] = 0.0; }
        } else {
            double s1, sq;
            if (z_stride == 2) {
                const double *z0 = za + (size_t)jlo * 2;
                const double *dz = zb + (size_t)jlo * 2;
                s1 = z0[0] + eps * dz[0];
                sq = z0[1] + eps * dz[1];
            } else {
                const double eps1 = 1.0 - eps;
                const double *z0 = za + (size_t)jlo * 6;
                const double *z1 = za + (size_t)(jlo + 1) * 6;
                s1 = (eps1 * z0[0] + eps * z1[0]) * E0;
                sq = (eps1 * z0[1] + eps * z1[1]) * E0;
            }
            const double oq =  sq * c2o;
            const double ou = -sq * s2o;
            if (add_mode) { dptr[0] += s1; dptr[1] += oq; dptr[2] += ou; }
            else          { dptr[0]  = s1; dptr[1]  = oq; dptr[2]  = ou; dptr[3] = 0.0; }
        }
    }
}

