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
