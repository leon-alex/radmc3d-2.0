/*
 * Hand-scheduled IEEE-754 exact AVX2+FMA numerical kernels for RADMC-3D.
 * Preserves exact double-precision arithmetic (no -ffast-math, no precision
 * reduction) with portable scalar fallbacks when AVX2 or FMA is unavailable.
 */

#ifdef __linux__
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <sched.h>
#include <unistd.h>
#endif

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__AVX2__) && defined(__FMA__)
#define RADMC_AVX2 1
#include <immintrin.h>
#else
#define RADMC_AVX2 0
#endif

/* The four-ray walkers have no scalar implementation in C. */
int radmc_has_avx2_walkers(void) { return RADMC_AVX2; }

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
#if RADMC_AVX2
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
#if RADMC_AVX2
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
#if RADMC_AVX2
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
#if RADMC_AVX2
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
#if RADMC_AVX2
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
#if RADMC_AVX2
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

        /* A subnormal pivot can overflow its reciprocal even when b / pivot
           is finite. Finish with the scalar division loop in that case. */
        if (fabs(c0[j]) < DBL_MIN || fabs(c1[j-1]) < DBL_MIN ||
            fabs(c2[j-2]) < DBL_MIN || fabs(c3[j-3]) < DBL_MIN) break;

#if RADMC_AVX2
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
#if RADMC_AVX2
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

#if RADMC_AVX2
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

#if RADMC_AVX2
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

/* ============================================================================
 * 4-photon AVX2 SIMD thermal Monte Carlo cell-walking kernels:
 *   1. radmc_mc_walk4_spher2d_avx2  (regular 2D spherical grids)
 *   2. radmc_mc_walk4_cart_reg_avx2 (regular 3D Cartesian grids)
 *
 * Advances 4 active in-grid photons simultaneously in AVX2 registers until at
 * least one lane reaches an interaction event (tau + dtau >= taupath), exits
 * the grid / enters vacuum, or encounters a rare fallback condition.
 * Exact IEEE-754 double-precision geometry matching amrray_step_spher_2d_reg
 * and amrray_step_cart_reg.
 * ============================================================================ */

#if RADMC_AVX2
/* A grazing ray may acquire a spurious entry but no return root. For pa>0
 * require the depth det/pa to exceed rounding error in ct2*xy2 - st2*z2. */
static inline __m256d cone_entry_mask(__m256d st2, __m256d ct2, __m256d xy2, __m256d pa, __m256d det)
{
    const __m256d zero = _mm256_setzero_pd();
    const __m256d tol = _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(1.e-14), ct2),
                                     _mm256_mul_pd(xy2, _mm256_max_pd(pa, zero)));
    return _mm256_and_pd(_mm256_cmp_pd(st2, zero, _CMP_GT_OQ), _mm256_cmp_pd(det, tol, _CMP_GT_OQ));
}
#endif

static inline void mc_deposit_cumen(
    double * __restrict cumen, int icell1, int nspec, int single_thr,
    double dep1, double dep2)
{
    const size_t base = (size_t)(icell1 - 1) * (size_t)nspec;
    if (single_thr) {
        cumen[base] += dep1;
        if (nspec == 2) cumen[base + 1] += dep2;
    } else {
        if (dep1 > 0.0) {
            double v1 = cumen[base] + dep1;
            __atomic_store(&cumen[base], &v1, __ATOMIC_RELAXED);
        }
        if (nspec == 2 && dep2 > 0.0) {
            double v2 = cumen[base + 1] + dep2;
            __atomic_store(&cumen[base + 1], &v2, __ATOMIC_RELAXED);
        }
    }
}

int radmc_mc_walk4_spher2d_avx2(
    int nx, int ny, int nspec, int mirror_eq, int single_thr,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    const double * __restrict dustdens,
    double * __restrict cumen,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    const double * __restrict ener,
    double * __restrict tau, const double * __restrict taupath,
    const double * __restrict ka1, const double * __restrict ks1,
    const double * __restrict ka2, const double * __restrict ks2,
    int * __restrict icell, int * __restrict ix, int * __restrict iy,
    double * __restrict prev_x, double * __restrict prev_y,
    double * __restrict prev_z, double * __restrict prev_dz,
    double * __restrict ds_out, double * __restrict dtau_out,
    double * __restrict aa1_out, double * __restrict aa2_out,
    double * __restrict as1_out, double * __restrict as2_out,
    int * __restrict icell_next_out, int * __restrict status_out)
{
    const double margin_small = 5.0e-12;
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d vtwo  = _mm256_set1_pd(2.0);
    const __m256d v1e50 = _mm256_set1_pd(1.0e50);

    __m256d vx       = _mm256_loadu_pd(rx);
    __m256d vy       = _mm256_loadu_pd(ry);
    __m256d vz       = _mm256_loadu_pd(rz);
    const __m256d vdx = _mm256_loadu_pd(rdx);
    const __m256d vdy = _mm256_loadu_pd(rdy);
    __m256d vdz      = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    const __m256d vener = _mm256_loadu_pd(ener);
    __m256d vtau     = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);
    const __m256d vka1 = _mm256_loadu_pd(ka1);
    const __m256d vks1 = _mm256_loadu_pd(ks1);
    const __m256d vka2 = (nspec == 2) ? _mm256_loadu_pd(ka2) : vzero;
    const __m256d vks2 = (nspec == 2) ? _mm256_loadu_pd(ks2) : vzero;

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];
    int ix0 = ix[0], ix1 = ix[1], ix2 = ix[2], ix3 = ix[3];
    int iy0 = iy[0], iy1 = iy[1], iy2 = iy[2], iy3 = iy[3];

    for (int step = 0; step < 100000; ++step) {
        /* 1. Geometry invariants for all 4 photons */
        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        /* 2. Radial spheres (1 4-wide vsqrtpd for all 4 photons) */
        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4];
        icr[0] = (hit_in_bits & 1) ? 1 : 2;
        icr[1] = (hit_in_bits & 2) ? 1 : 2;
        icr[2] = (hit_in_bits & 4) ? 1 : 2;
        icr[3] = (hit_in_bits & 8) ? 1 : 2;

        /* 3. Load and transpose theta-cone table (4x4 AVX2 transpose) */
        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);

        const int tq0 = topq[iy0 - 1], tq1 = topq[iy1 - 1];
        const int tq2 = topq[iy2 - 1], tq3 = topq[iy3 - 1];
        const int tq_arr[4] = { tq0, tq1, tq2, tq3 };

        /* 3a. Equator crossing where ct2_2 == 0 */
        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) {
                    if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
                }
            }
        }

        /* 3b. Theta cone 1 (st2_1 > 0) */
        {
            const __m256d vpa = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);

            /* Case A: hb < 0 && pc > 0 && pre-check */
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(
                    _mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ),
                    _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));

            /* Case B: hb >= 0 && pa < 0 && pre-check */
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(
                    _mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ),
                    _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));

            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) {
                        if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                    }
                }
            }
        }

        /* 3c. Theta cone 2 (ct2_2 != 0) */
        if (ct2_zero_bits != 15) {
            const __m256d vpa = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(
                m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);

            /* Case A: hb > 0 && pc < 0 && pre-check */
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(
                    _mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ),
                    _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));

            /* Case B: hb <= 0 && pa > 0 && pre-check */
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(
                    _mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ),
                    _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));

            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) {
                        if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                    }
                }
            }
        }

        /* 4. Opacity, dtau, and interaction test */
        __m256d vaa1, vaa2, vas1, vas2, valpha;
        if (nspec == 1) {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[ic3 - 1], dustdens[ic2 - 1], dustdens[ic1 - 1], dustdens[ic0 - 1]);
            vaa1   = _mm256_mul_pd(vrho1, vka1);
            vas1   = _mm256_mul_pd(vrho1, vks1);
            vaa2   = vzero;
            vas2   = vzero;
            valpha = _mm256_add_pd(vaa1, vas1);
        } else {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[2*(ic3-1)], dustdens[2*(ic2-1)], dustdens[2*(ic1-1)], dustdens[2*(ic0-1)]);
            const __m256d vrho2 = _mm256_set_pd(
                dustdens[2*(ic3-1)+1], dustdens[2*(ic2-1)+1], dustdens[2*(ic1-1)+1], dustdens[2*(ic0-1)+1]);
            vaa1   = _mm256_mul_pd(vrho1, vka1);
            vaa2   = _mm256_mul_pd(vrho2, vka2);
            vas1   = _mm256_mul_pd(vrho1, vks1);
            vas2   = _mm256_mul_pd(vrho2, vks2);
            valpha = _mm256_add_pd(_mm256_add_pd(vaa1, vaa2), _mm256_add_pd(vas1, vas2));
        }

        const __m256d vdtau     = _mm256_mul_pd(valpha, vcross_ds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const int ev_mask       = _mm256_movemask_pd(_mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ));

        /* Compute proposed next positions and full-step energy deposits in AVX2 */
        const __m256d vnx   = _mm256_fmadd_pd(vcross_ds, vdx, vx);
        const __m256d vny   = _mm256_fmadd_pd(vcross_ds, vdy, vy);
        const __m256d vnz   = _mm256_fmadd_pd(vcross_ds, vdz, vz);
        const __m256d vdum  = _mm256_mul_pd(vcross_ds, vener);
        const __m256d vdep1 = _mm256_mul_pd(vdum, vaa1);
        const __m256d vdep2 = (nspec == 2) ? _mm256_mul_pd(vdum, vaa2) : vzero;

        double dep1_a[4], dep2_a[4];
        _mm256_storeu_pd(dep1_a, vdep1);
        if (nspec == 2) _mm256_storeu_pd(dep2_a, vdep2);
        else { dep2_a[0] = 0.0; dep2_a[1] = 0.0; dep2_a[2] = 0.0; dep2_a[3] = 0.0; }

        if (ev_mask == 0) {
            /* Fast common path: all 4 lanes cross their cell walls */
            mc_deposit_cumen(cumen, ic0, nspec, single_thr, dep1_a[0], dep2_a[0]);
            mc_deposit_cumen(cumen, ic1, nspec, single_thr, dep1_a[1], dep2_a[1]);
            mc_deposit_cumen(cumen, ic2, nspec, single_thr, dep1_a[2], dep2_a[2]);
            mc_deposit_cumen(cumen, ic3, nspec, single_thr, dep1_a[3], dep2_a[3]);

            vtau = vtau_next;

            /* Fast check: any boundary exit, z-clamp, or equator mirror? */
            double nx_a[4], ny_a[4], nz_a[4];
            _mm256_storeu_pd(nx_a, vnx);
            _mm256_storeu_pd(ny_a, vny);
            _mm256_storeu_pd(nz_a, vnz);

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0;
            int dz_changed = 0;
            int pos_changed = 0;

            for (int k = 0; k < 4; ++k) {
                const int tq = tq_arr[k];
                if (tq) {
                    if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; }
                } else {
                    if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; }
                }
                const int is_eq = ((ct2_zero_bits & (1 << k)) != 0) && (icr[k] == (tq ? 4 : 3));
                if (is_eq) {
                    nz_a[k] = 0.0;
                    pos_changed = 1;
                    if (mirror_eq) {
                        rdz[k] = fabs(rdz[k]);
                        dz_changed = 1;
                    }
                }
                const int c = icr[k];
                if (c == 1) {
                    if (ix_a[k] > 1) {
                        ix_a[k] -= 1; ic_a[k] -= 1;
                    } else {
                        const double d = 1.0 - margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                } else if (c == 2) {
                    if (ix_a[k] < nx) {
                        ix_a[k] += 1; ic_a[k] += 1;
                    } else {
                        const double d = 1.0 + margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 2; stop_mask |= (1 << k);
                    }
                } else if (c == 3) {
                    if (iy_a[k] > 1) {
                        iy_a[k] -= 1; ic_a[k] -= nx;
                    } else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d;
                        nz_a[k] += margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                } else { /* c == 4 */
                    if (is_eq && mirror_eq) {
                        /* stay in same cell */
                    } else if (iy_a[k] < ny) {
                        iy_a[k] += 1; ic_a[k] += nx;
                    } else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d;
                        nz_a[k] -= margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                }
            }

            if (stop_mask != 0) {
                for (int k = 0; k < 4; ++k) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k];
                }
                _mm256_storeu_pd(tau, vtau);
                return stop_mask;
            }

            if (pos_changed) {
                vx = _mm256_loadu_pd(nx_a);
                vy = _mm256_loadu_pd(ny_a);
                vz = _mm256_loadu_pd(nz_a);
            } else {
                vx = vnx; vy = vny; vz = vnz;
            }
            if (dz_changed) vdz = _mm256_loadu_pd(rdz);
            ix0 = ix_a[0]; ix1 = ix_a[1]; ix2 = ix_a[2]; ix3 = ix_a[3];
            iy0 = iy_a[0]; iy1 = iy_a[1]; iy2 = iy_a[2]; iy3 = iy_a[3];
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            /* At least one lane hit tau + dtau >= taupath */
            double px_a[4], py_a[4], pz_a[4], pdz_a[4];
            double nx_a[4], ny_a[4], nz_a[4], tau_a[4], taun_a[4];
            double ds_a[4], dtau_a[4], aa1_a[4], aa2_a[4], as1_a[4], as2_a[4];
            _mm256_storeu_pd(px_a, vx);    _mm256_storeu_pd(py_a, vy);
            _mm256_storeu_pd(pz_a, vz);    _mm256_storeu_pd(pdz_a, vdz);
            _mm256_storeu_pd(nx_a, vnx);   _mm256_storeu_pd(ny_a, vny);
            _mm256_storeu_pd(nz_a, vnz);   _mm256_storeu_pd(tau_a, vtau);
            _mm256_storeu_pd(taun_a, vtau_next);
            _mm256_storeu_pd(ds_a, vcross_ds);
            _mm256_storeu_pd(dtau_a, vdtau);
            _mm256_storeu_pd(aa1_a, vaa1); _mm256_storeu_pd(aa2_a, vaa2);
            _mm256_storeu_pd(as1_a, vas1); _mm256_storeu_pd(as2_a, vas2);

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0;

            for (int k = 0; k < 4; ++k) {
                if (ev_mask & (1 << k)) {
                    prev_x[k]  = px_a[k];  prev_y[k]  = py_a[k];
                    prev_z[k]  = pz_a[k];  prev_dz[k] = pdz_a[k];
                    rx[k]      = px_a[k];  ry[k]      = py_a[k];  rz[k] = pz_a[k];
                    tau[k]     = tau_a[k];
                    ds_out[k]  = ds_a[k];  dtau_out[k] = dtau_a[k];
                    aa1_out[k] = aa1_a[k]; aa2_out[k]  = aa2_a[k];
                    as1_out[k] = as1_a[k]; as2_out[k]  = as2_a[k];
                    ix[k]      = ix_a[k];  iy[k]       = iy_a[k];
                    icell[k]   = ic_a[k];
                    const int c = icr[k];
                    const int tq = tq_arr[k];
                    const int is_eq = ((ct2_zero_bits & (1 << k)) != 0) && (c == (tq ? 4 : 3));
                    if (c == 1)      icell_next_out[k] = (ix_a[k] > 1) ? (ic_a[k] - 1) : 0;
                    else if (c == 2) icell_next_out[k] = (ix_a[k] < nx) ? (ic_a[k] + 1) : 0;
                    else if (c == 3) icell_next_out[k] = (iy_a[k] > 1) ? (ic_a[k] - nx) : 0;
                    else             icell_next_out[k] = (is_eq && mirror_eq) ? ic_a[k] : ((iy_a[k] < ny) ? (ic_a[k] + nx) : 0);
                    status_out[k] = 1;
                    stop_mask |= (1 << k);
                } else {
                    mc_deposit_cumen(cumen, ic_a[k], nspec, single_thr, dep1_a[k], dep2_a[k]);
                    tau[k] = taun_a[k];
                    const int tq = tq_arr[k];
                    if (tq) { if (nz_a[k] < 0.0) nz_a[k] = 0.0; }
                    else    { if (nz_a[k] > 0.0) nz_a[k] = 0.0; }
                    const int c = icr[k];
                    const int is_eq = ((ct2_zero_bits & (1 << k)) != 0) && (c == (tq ? 4 : 3));
                    if (is_eq) {
                        nz_a[k] = 0.0;
                        if (mirror_eq) rdz[k] = fabs(rdz[k]);
                    }
                    if (c == 1) {
                        if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                        else {
                            const double d = 1.0 - margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    } else if (c == 2) {
                        if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                        else {
                            const double d = 1.0 + margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 2; stop_mask |= (1 << k);
                        }
                    } else if (c == 3) {
                        if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d;
                            nz_a[k] += margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    } else {
                        if (is_eq && mirror_eq) {
                            /* stay */
                        } else if (iy_a[k] < ny) {
                            iy_a[k] += 1; ic_a[k] += nx;
                        } else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d;
                            nz_a[k] -= margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    }
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(tau, vtau);
    ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
    iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)nx; (void)ny; (void)nspec; (void)mirror_eq; (void)single_thr;
    (void)rsq; (void)th; (void)topq; (void)dustdens; (void)cumen;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)dxy2; (void)dz2; (void)ener; (void)tau; (void)taupath;
    (void)ka1; (void)ks1; (void)ka2; (void)ks2; (void)icell; (void)ix; (void)iy;
    (void)prev_x; (void)prev_y; (void)prev_z; (void)prev_dz;
    (void)ds_out; (void)dtau_out; (void)aa1_out; (void)aa2_out;
    (void)as1_out; (void)as2_out; (void)icell_next_out;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


static inline int amr_descend_flat(
    int inod, int idir, int ilr,
    int xdim, int ydim, int zdim,
    const double * __restrict node_xc,
    const int * __restrict node_child,
    double *px, double *py, double *pz)
{
    const double tiny_val = 1.0e-12;
    double x = *px, y = *py, z = *pz;
    int nxt = 0;
    while (inod > 0) {
        const double *nc = node_xc + (size_t)(inod - 1) * 3;
        int ixc = 1, iyc = 1, izc = 1;
        if (idir == 1) {
            ixc = ilr;
            if (ydim == 1) {
                if (y < nc[1]) iyc = 1;
                else if (y > nc[1]) iyc = 2;
                else { y -= tiny_val * (fabs(y) + 1.59283e-95); iyc = 1; }
            }
            if (zdim == 1) {
                if (z < nc[2]) izc = 1;
                else if (z > nc[2]) izc = 2;
                else { z -= tiny_val * (fabs(z) + 1.25781e-95); izc = 1; }
            }
        } else if (idir == 2) {
            iyc = ilr;
            if (xdim == 1) {
                if (x < nc[0]) ixc = 1;
                else if (x > nc[0]) ixc = 2;
                else { x -= tiny_val * (fabs(x) + 1.65934e-95); ixc = 1; }
            }
            if (zdim == 1) {
                if (z < nc[2]) izc = 1;
                else if (z > nc[2]) izc = 2;
                else { z -= tiny_val * (fabs(z) + 1.27404e-95); izc = 1; }
            }
        } else {
            izc = ilr;
            if (xdim == 1) {
                if (x < nc[0]) ixc = 1;
                else if (x > nc[0]) ixc = 2;
                else { x -= tiny_val * (fabs(x) + 1.04713e-95); ixc = 1; }
            }
            if (ydim == 1) {
                if (y < nc[1]) iyc = 1;
                else if (y > nc[1]) iyc = 2;
                else { y -= tiny_val * (fabs(y) + 1.75498e-95); iyc = 1; }
            }
        }
        const int cidx = (ixc - 1) + 2 * (iyc - 1) + 4 * (izc - 1);
        nxt = node_child[(size_t)(inod - 1) * 8 + (size_t)cidx];
        if (nxt > 0) break;
        inod = -nxt;
    }
    *px = x; *py = y; *pz = z;
    return nxt;
}

int radmc_mc_walk4_cart_amr_avx2(
    int xdim, int ydim, int zdim, int nspec, int single_thr,
    const double * __restrict leaf_bounds,
    const int * __restrict leaf_info,
    const double * __restrict node_xc,
    const int * __restrict node_child,
    const double * __restrict dustdens,
    double * __restrict cumen,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    const double * __restrict ener,
    double * __restrict tau, const double * __restrict taupath,
    const double * __restrict ka1, const double * __restrict ks1,
    const double * __restrict ka2, const double * __restrict ks2,
    int * __restrict icell,
    double * __restrict prev_x, double * __restrict prev_y, double * __restrict prev_z,
    double * __restrict ds_out, double * __restrict dtau_out,
    double * __restrict aa1_out, double * __restrict aa2_out,
    double * __restrict as1_out, double * __restrict as2_out,
    int * __restrict icell_next_out, int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d v1e99 = _mm256_set1_pd(1.0e99);

    __m256d vx = _mm256_loadu_pd(rx);
    __m256d vy = _mm256_loadu_pd(ry);
    __m256d vz = _mm256_loadu_pd(rz);
    const __m256d vdx = _mm256_loadu_pd(rdx);
    const __m256d vdy = _mm256_loadu_pd(rdy);
    const __m256d vdz = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    const __m256d vener  = _mm256_loadu_pd(ener);
    __m256d vtau         = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);
    const __m256d vka1 = _mm256_loadu_pd(ka1);
    const __m256d vks1 = _mm256_loadu_pd(ks1);
    const __m256d vka2 = (nspec == 2) ? _mm256_loadu_pd(ka2) : vzero;
    const __m256d vks2 = (nspec == 2) ? _mm256_loadu_pd(ks2) : vzero;

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];

    for (int step = 0; step < 100000; ++step) {
        const double *b0 = leaf_bounds + (size_t)(ic0 - 1) * 6;
        const double *b1 = leaf_bounds + (size_t)(ic1 - 1) * 6;
        const double *b2 = leaf_bounds + (size_t)(ic2 - 1) * 6;
        const double *b3 = leaf_bounds + (size_t)(ic3 - 1) * 6;

        const __m256d vx1 = _mm256_set_pd(b3[0], b2[0], b1[0], b0[0]);
        const __m256d vx2 = _mm256_set_pd(b3[1], b2[1], b1[1], b0[1]);
        const __m256d vy1 = _mm256_set_pd(b3[2], b2[2], b1[2], b0[2]);
        const __m256d vy2 = _mm256_set_pd(b3[3], b2[3], b1[3], b0[3]);
        const __m256d vz1 = _mm256_set_pd(b3[4], b2[4], b1[4], b0[4]);
        const __m256d vz2 = _mm256_set_pd(b3[5], b2[5], b1[5], b0[5]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ)));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(tau, vtau);
            icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
            for (int k = 0; k < 4; ++k) if (tie_bits & (1 << k)) status_out[k] = 4;
            return tie_bits;
        }

        const __m256d m_x_lt_y  = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy     = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        const __m256d vds       = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x   = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y   = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        __m256d vaa1, vaa2, vas1, vas2, valpha;
        if (nspec == 1) {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[ic3 - 1], dustdens[ic2 - 1], dustdens[ic1 - 1], dustdens[ic0 - 1]);
            vaa1 = _mm256_mul_pd(vrho1, vka1);
            vas1 = _mm256_mul_pd(vrho1, vks1);
            vaa2 = vzero; vas2 = vzero;
            valpha = _mm256_add_pd(vaa1, vas1);
        } else {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[2*(ic3-1)], dustdens[2*(ic2-1)], dustdens[2*(ic1-1)], dustdens[2*(ic0-1)]);
            const __m256d vrho2 = _mm256_set_pd(
                dustdens[2*(ic3-1)+1], dustdens[2*(ic2-1)+1], dustdens[2*(ic1-1)+1], dustdens[2*(ic0-1)+1]);
            vaa1 = _mm256_mul_pd(vrho1, vka1); vaa2 = _mm256_mul_pd(vrho2, vka2);
            vas1 = _mm256_mul_pd(vrho1, vks1); vas2 = _mm256_mul_pd(vrho2, vks2);
            valpha = _mm256_add_pd(_mm256_add_pd(vaa1, vaa2), _mm256_add_pd(vas1, vas2));
        }

        const __m256d vdtau     = _mm256_mul_pd(valpha, vds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const int ev_mask       = _mm256_movemask_pd(_mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ));

        const __m256d vnx = _mm256_blendv_pd(
            _mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
        const __m256d vny = _mm256_blendv_pd(
            _mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
        const __m256d vnz = _mm256_blendv_pd(
            vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);

        const __m256d vdum  = _mm256_mul_pd(vds, vener);
        const __m256d vdep1 = _mm256_mul_pd(vdum, vaa1);
        const __m256d vdep2 = (nspec == 2) ? _mm256_mul_pd(vdum, vaa2) : vzero;

        double dep1_a[4], dep2_a[4];
        _mm256_storeu_pd(dep1_a, vdep1);
        if (nspec == 2) _mm256_storeu_pd(dep2_a, vdep2);
        else { dep2_a[0] = 0.0; dep2_a[1] = 0.0; dep2_a[2] = 0.0; dep2_a[3] = 0.0; }

        const int dirx_bits = _mm256_movemask_pd(m_dir_x);
        const int diry_bits = _mm256_movemask_pd(m_dir_y);

        if (ev_mask == 0) {
            mc_deposit_cumen(cumen, ic0, nspec, single_thr, dep1_a[0], dep2_a[0]);
            mc_deposit_cumen(cumen, ic1, nspec, single_thr, dep1_a[1], dep2_a[1]);
            mc_deposit_cumen(cumen, ic2, nspec, single_thr, dep1_a[2], dep2_a[2]);
            mc_deposit_cumen(cumen, ic3, nspec, single_thr, dep1_a[3], dep2_a[3]);

            vtau = vtau_next;
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0;
            int pos_nudged = 0;
            double nx_a[4], ny_a[4], nz_a[4];
            int unpacked = 0;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                const int *info = leaf_info + (size_t)(ic_a[k] - 1) * 10;
                int idir, ilr, nxt;
                if (dirx_bits & bit) {
                    idir = 1;
                    if (dx_pos_bits & bit) { ilr = 1; nxt = info[5]; }
                    else                   { ilr = 2; nxt = info[4]; }
                } else if (diry_bits & bit) {
                    idir = 2;
                    if (dy_pos_bits & bit) { ilr = 1; nxt = info[7]; }
                    else                   { ilr = 2; nxt = info[6]; }
                } else {
                    idir = 3;
                    if (dz_pos_bits & bit) { ilr = 1; nxt = info[9]; }
                    else                   { ilr = 2; nxt = info[8]; }
                }
                if (nxt > 0) {
                    ic_a[k] = nxt;
                } else if (nxt == 0) {
                    ic_a[k] = 0; status_out[k] = 2; stop_mask |= bit;
                } else {
                    if (!unpacked) {
                        _mm256_storeu_pd(nx_a, vnx);
                        _mm256_storeu_pd(ny_a, vny);
                        _mm256_storeu_pd(nz_a, vnz);
                        unpacked = 1;
                    }
                    double xk = nx_a[k], yk = ny_a[k], zk = nz_a[k];
                    ic_a[k] = amr_descend_flat(-nxt, idir, ilr, xdim, ydim, zdim, node_xc, node_child, &xk, &yk, &zk);
                    if (xk != nx_a[k] || yk != ny_a[k] || zk != nz_a[k]) {
                        nx_a[k] = xk; ny_a[k] = yk; nz_a[k] = zk; pos_nudged = 1;
                    }
                }
            }

            if (stop_mask != 0) {
                if (!unpacked) {
                    _mm256_storeu_pd(rx, vnx); _mm256_storeu_pd(ry, vny); _mm256_storeu_pd(rz, vnz);
                } else {
                    for (int k = 0; k < 4; ++k) { rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k]; }
                }
                _mm256_storeu_pd(tau, vtau);
                for (int k = 0; k < 4; ++k) icell[k] = ic_a[k];
                return stop_mask;
            }
            if (pos_nudged) {
                vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a);
            } else {
                vx = vnx; vy = vny; vz = vnz;
            }
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            double px_a[4], py_a[4], pz_a[4], nx_a[4], ny_a[4], nz_a[4];
            double tau_a[4], taun_a[4], ds_a[4], dtau_a[4];
            double aa1_a[4], aa2_a[4], as1_a[4], as2_a[4];
            _mm256_storeu_pd(px_a, vx);    _mm256_storeu_pd(py_a, vy);    _mm256_storeu_pd(pz_a, vz);
            _mm256_storeu_pd(nx_a, vnx);   _mm256_storeu_pd(ny_a, vny);   _mm256_storeu_pd(nz_a, vnz);
            _mm256_storeu_pd(tau_a, vtau); _mm256_storeu_pd(taun_a, vtau_next);
            _mm256_storeu_pd(ds_a, vds);   _mm256_storeu_pd(dtau_a, vdtau);
            _mm256_storeu_pd(aa1_a, vaa1); _mm256_storeu_pd(aa2_a, vaa2);
            _mm256_storeu_pd(as1_a, vas1); _mm256_storeu_pd(as2_a, vas2);

            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (ev_mask & bit) {
                    prev_x[k] = px_a[k]; prev_y[k] = py_a[k]; prev_z[k] = pz_a[k];
                    rx[k] = px_a[k]; ry[k] = py_a[k]; rz[k] = pz_a[k];
                    tau[k] = tau_a[k];
                    ds_out[k] = ds_a[k]; dtau_out[k] = dtau_a[k];
                    aa1_out[k] = aa1_a[k]; aa2_out[k] = aa2_a[k];
                    as1_out[k] = as1_a[k]; as2_out[k] = as2_a[k];
                    icell[k] = ic_a[k];
                    icell_next_out[k] = ic_a[k];
                    status_out[k] = 1;
                    stop_mask |= bit;
                } else {
                    mc_deposit_cumen(cumen, ic_a[k], nspec, single_thr, dep1_a[k], dep2_a[k]);
                    tau[k] = taun_a[k];
                    const int *info = leaf_info + (size_t)(ic_a[k] - 1) * 10;
                    int idir, ilr, nxt;
                    if (dirx_bits & bit) {
                        idir = 1;
                        if (dx_pos_bits & bit) { ilr = 1; nxt = info[5]; }
                        else                   { ilr = 2; nxt = info[4]; }
                    } else if (diry_bits & bit) {
                        idir = 2;
                        if (dy_pos_bits & bit) { ilr = 1; nxt = info[7]; }
                        else                   { ilr = 2; nxt = info[6]; }
                    } else {
                        idir = 3;
                        if (dz_pos_bits & bit) { ilr = 1; nxt = info[9]; }
                        else                   { ilr = 2; nxt = info[8]; }
                    }
                    if (nxt > 0) {
                        ic_a[k] = nxt;
                    } else if (nxt == 0) {
                        ic_a[k] = 0; status_out[k] = 2; stop_mask |= bit;
                    } else {
                        ic_a[k] = amr_descend_flat(-nxt, idir, ilr, xdim, ydim, zdim, node_xc, node_child,
                                                   &nx_a[k], &ny_a[k], &nz_a[k]);
                    }
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(tau, vtau);
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)xdim; (void)ydim; (void)zdim; (void)nspec; (void)single_thr;
    (void)leaf_bounds; (void)leaf_info; (void)node_xc; (void)node_child;
    (void)dustdens; (void)cumen; (void)rx; (void)ry; (void)rz;
    (void)rdx; (void)rdy; (void)rdz; (void)invdx; (void)invdy; (void)invdz;
    (void)ener; (void)tau; (void)taupath; (void)ka1; (void)ks1; (void)ka2; (void)ks2;
    (void)icell; (void)prev_x; (void)prev_y; (void)prev_z;
    (void)ds_out; (void)dtau_out; (void)aa1_out; (void)aa2_out;
    (void)as1_out; (void)as2_out; (void)icell_next_out;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


int radmc_mc_walk4_cart_reg_avx2(
    int nx, int ny, int nz, int nspec, int single_thr,
    const double * __restrict xi_x,
    const double * __restrict xi_y,
    const double * __restrict xi_z,
    const double * __restrict dustdens,
    double * __restrict cumen,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    const double * __restrict ener,
    double * __restrict tau, const double * __restrict taupath,
    const double * __restrict ka1, const double * __restrict ks1,
    const double * __restrict ka2, const double * __restrict ks2,
    int * __restrict icell, int * __restrict ix, int * __restrict iy, int * __restrict iz,
    double * __restrict prev_x, double * __restrict prev_y, double * __restrict prev_z,
    double * __restrict ds_out, double * __restrict dtau_out,
    double * __restrict aa1_out, double * __restrict aa2_out,
    double * __restrict as1_out, double * __restrict as2_out,
    int * __restrict icell_next_out, int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d v1e99 = _mm256_set1_pd(1.0e99);
    const int nxy = nx * ny;

    __m256d vx = _mm256_loadu_pd(rx);
    __m256d vy = _mm256_loadu_pd(ry);
    __m256d vz = _mm256_loadu_pd(rz);
    const __m256d vdx = _mm256_loadu_pd(rdx);
    const __m256d vdy = _mm256_loadu_pd(rdy);
    const __m256d vdz = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    const __m256d vener  = _mm256_loadu_pd(ener);
    __m256d vtau         = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);
    const __m256d vka1 = _mm256_loadu_pd(ka1);
    const __m256d vks1 = _mm256_loadu_pd(ks1);
    const __m256d vka2 = (nspec == 2) ? _mm256_loadu_pd(ka2) : vzero;
    const __m256d vks2 = (nspec == 2) ? _mm256_loadu_pd(ks2) : vzero;

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];
    int ix0 = ix[0], ix1 = ix[1], ix2 = ix[2], ix3 = ix[3];
    int iy0 = iy[0], iy1 = iy[1], iy2 = iy[2], iy3 = iy[3];
    int iz0 = iz[0], iz1 = iz[1], iz2 = iz[2], iz3 = iz[3];

    for (int step = 0; step < 100000; ++step) {
        const __m256d vx1 = _mm256_set_pd(xi_x[ix3 - 1], xi_x[ix2 - 1], xi_x[ix1 - 1], xi_x[ix0 - 1]);
        const __m256d vx2 = _mm256_set_pd(xi_x[ix3],     xi_x[ix2],     xi_x[ix1],     xi_x[ix0]);
        const __m256d vy1 = _mm256_set_pd(xi_y[iy3 - 1], xi_y[iy2 - 1], xi_y[iy1 - 1], xi_y[iy0 - 1]);
        const __m256d vy2 = _mm256_set_pd(xi_y[iy3],     xi_y[iy2],     xi_y[iy1],     xi_y[iy0]);
        const __m256d vz1 = _mm256_set_pd(xi_z[iz3 - 1], xi_z[iz2 - 1], xi_z[iz1 - 1], xi_z[iz0 - 1]);
        const __m256d vz2 = _mm256_set_pd(xi_z[iz3],     xi_z[iz2],     xi_z[iz1],     xi_z[iz0]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ)));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(tau, vtau);
            ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
            iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
            iz[0] = iz0; iz[1] = iz1; iz[2] = iz2; iz[3] = iz3;
            icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
            for (int k = 0; k < 4; ++k) if (tie_bits & (1 << k)) status_out[k] = 4;
            return tie_bits;
        }

        const __m256d m_x_lt_y = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy    = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        const __m256d vds      = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x  = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y  = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        __m256d vaa1, vaa2, vas1, vas2, valpha;
        if (nspec == 1) {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[ic3 - 1], dustdens[ic2 - 1], dustdens[ic1 - 1], dustdens[ic0 - 1]);
            vaa1   = _mm256_mul_pd(vrho1, vka1);
            vas1   = _mm256_mul_pd(vrho1, vks1);
            vaa2   = vzero;
            vas2   = vzero;
            valpha = _mm256_add_pd(vaa1, vas1);
        } else {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[2*(ic3-1)], dustdens[2*(ic2-1)], dustdens[2*(ic1-1)], dustdens[2*(ic0-1)]);
            const __m256d vrho2 = _mm256_set_pd(
                dustdens[2*(ic3-1)+1], dustdens[2*(ic2-1)+1], dustdens[2*(ic1-1)+1], dustdens[2*(ic0-1)+1]);
            vaa1   = _mm256_mul_pd(vrho1, vka1);
            vaa2   = _mm256_mul_pd(vrho2, vka2);
            vas1   = _mm256_mul_pd(vrho1, vks1);
            vas2   = _mm256_mul_pd(vrho2, vks2);
            valpha = _mm256_add_pd(_mm256_add_pd(vaa1, vaa2), _mm256_add_pd(vas1, vas2));
        }

        const __m256d vdtau     = _mm256_mul_pd(valpha, vds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const int ev_mask       = _mm256_movemask_pd(_mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ));

        /* Clamped next coordinates with exact face snap */
        const __m256d vnx = _mm256_blendv_pd(
            _mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
        const __m256d vny = _mm256_blendv_pd(
            _mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
        const __m256d vnz = _mm256_blendv_pd(
            vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);

        const __m256d vdum  = _mm256_mul_pd(vds, vener);
        const __m256d vdep1 = _mm256_mul_pd(vdum, vaa1);
        const __m256d vdep2 = (nspec == 2) ? _mm256_mul_pd(vdum, vaa2) : vzero;

        double dep1_a[4], dep2_a[4];
        _mm256_storeu_pd(dep1_a, vdep1);
        if (nspec == 2) _mm256_storeu_pd(dep2_a, vdep2);
        else { dep2_a[0] = 0.0; dep2_a[1] = 0.0; dep2_a[2] = 0.0; dep2_a[3] = 0.0; }

        const int dirx_bits = _mm256_movemask_pd(m_dir_x);
        const int diry_bits = _mm256_movemask_pd(m_dir_y);

        if (ev_mask == 0) {
            mc_deposit_cumen(cumen, ic0, nspec, single_thr, dep1_a[0], dep2_a[0]);
            mc_deposit_cumen(cumen, ic1, nspec, single_thr, dep1_a[1], dep2_a[1]);
            mc_deposit_cumen(cumen, ic2, nspec, single_thr, dep1_a[2], dep2_a[2]);
            mc_deposit_cumen(cumen, ic3, nspec, single_thr, dep1_a[3], dep2_a[3]);

            vx = vnx; vy = vny; vz = vnz; vtau = vtau_next;

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (dirx_bits & bit) {
                    if (dx_pos_bits & bit) {
                        if (++ix_a[k] > nx) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] += 1;
                    } else {
                        if (--ix_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] -= 1;
                    }
                } else if (diry_bits & bit) {
                    if (dy_pos_bits & bit) {
                        if (++iy_a[k] > ny) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] += nx;
                    } else {
                        if (--iy_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] -= nx;
                    }
                } else {
                    if (dz_pos_bits & bit) {
                        if (++iz_a[k] > nz) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] += nxy;
                    } else {
                        if (--iz_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] -= nxy;
                    }
                }
            }

            if (stop_mask != 0) {
                _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
                _mm256_storeu_pd(tau, vtau);
                for (int k = 0; k < 4; ++k) {
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
                return stop_mask;
            }
            ix0 = ix_a[0]; ix1 = ix_a[1]; ix2 = ix_a[2]; ix3 = ix_a[3];
            iy0 = iy_a[0]; iy1 = iy_a[1]; iy2 = iy_a[2]; iy3 = iy_a[3];
            iz0 = iz_a[0]; iz1 = iz_a[1]; iz2 = iz_a[2]; iz3 = iz_a[3];
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            double px_a[4], py_a[4], pz_a[4], nx_a[4], ny_a[4], nz_a[4];
            double tau_a[4], taun_a[4], ds_a[4], dtau_a[4];
            double aa1_a[4], aa2_a[4], as1_a[4], as2_a[4];
            _mm256_storeu_pd(px_a, vx);    _mm256_storeu_pd(py_a, vy);    _mm256_storeu_pd(pz_a, vz);
            _mm256_storeu_pd(nx_a, vnx);   _mm256_storeu_pd(ny_a, vny);   _mm256_storeu_pd(nz_a, vnz);
            _mm256_storeu_pd(tau_a, vtau); _mm256_storeu_pd(taun_a, vtau_next);
            _mm256_storeu_pd(ds_a, vds);   _mm256_storeu_pd(dtau_a, vdtau);
            _mm256_storeu_pd(aa1_a, vaa1); _mm256_storeu_pd(aa2_a, vaa2);
            _mm256_storeu_pd(as1_a, vas1); _mm256_storeu_pd(as2_a, vas2);

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (ev_mask & bit) {
                    prev_x[k] = px_a[k]; prev_y[k] = py_a[k]; prev_z[k] = pz_a[k];
                    rx[k] = px_a[k]; ry[k] = py_a[k]; rz[k] = pz_a[k];
                    tau[k] = tau_a[k];
                    ds_out[k] = ds_a[k]; dtau_out[k] = dtau_a[k];
                    aa1_out[k] = aa1_a[k]; aa2_out[k] = aa2_a[k];
                    as1_out[k] = as1_a[k]; as2_out[k] = as2_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                    if (dirx_bits & bit)
                        icell_next_out[k] = (dx_pos_bits & bit) ? ((ix_a[k] < nx) ? ic_a[k]+1 : 0) : ((ix_a[k] > 1) ? ic_a[k]-1 : 0);
                    else if (diry_bits & bit)
                        icell_next_out[k] = (dy_pos_bits & bit) ? ((iy_a[k] < ny) ? ic_a[k]+nx : 0) : ((iy_a[k] > 1) ? ic_a[k]-nx : 0);
                    else
                        icell_next_out[k] = (dz_pos_bits & bit) ? ((iz_a[k] < nz) ? ic_a[k]+nxy : 0) : ((iz_a[k] > 1) ? ic_a[k]-nxy : 0);
                    status_out[k] = 1;
                    stop_mask |= bit;
                } else {
                    mc_deposit_cumen(cumen, ic_a[k], nspec, single_thr, dep1_a[k], dep2_a[k]);
                    tau[k] = taun_a[k];
                    if (dirx_bits & bit) {
                        if (dx_pos_bits & bit) {
                            if (++ix_a[k] > nx) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] += 1;
                        } else {
                            if (--ix_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] -= 1;
                        }
                    } else if (diry_bits & bit) {
                        if (dy_pos_bits & bit) {
                            if (++iy_a[k] > ny) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] += nx;
                        } else {
                            if (--iy_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] -= nx;
                        }
                    } else {
                        if (dz_pos_bits & bit) {
                            if (++iz_a[k] > nz) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] += nxy;
                        } else {
                            if (--iz_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] -= nxy;
                        }
                    }
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(tau, vtau);
    ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
    iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
    iz[0] = iz0; iz[1] = iz1; iz[2] = iz2; iz[3] = iz3;
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)nx; (void)ny; (void)nz; (void)nspec; (void)single_thr;
    (void)xi_x; (void)xi_y; (void)xi_z; (void)dustdens; (void)cumen;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)invdx; (void)invdy; (void)invdz; (void)ener; (void)tau; (void)taupath;
    (void)ka1; (void)ks1; (void)ka2; (void)ks2; (void)icell; (void)ix; (void)iy; (void)iz;
    (void)prev_x; (void)prev_y; (void)prev_z;
    (void)ds_out; (void)dtau_out; (void)aa1_out; (void)aa2_out;
    (void)as1_out; (void)as2_out; (void)icell_next_out;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}

/* ============================================================================
 * Double-precision AVX2 exp(-x) for x >= 0
 * (Cody-Waite 89-bit ln(2) range reduction + 13th-order Estrin polynomial).
 * Target error < 0.7 ULP across [0, 708]. Flush subnormal results to zero.
 * ============================================================================ */
#if RADMC_AVX2
static inline __m256d exp_neg_avx2_pd(__m256d x)
{
    const __m256d vzero    = _mm256_setzero_pd();
    const __m256d vone     = _mm256_set1_pd(1.0);
    const __m256d vclamp   = _mm256_set1_pd(708.39641853226408);
    const __m256d vinv_ln2 = _mm256_set1_pd(1.44269504088896340736);
    const __m256d vln2_hi  = _mm256_set1_pd(0x1.62e42fef00000p-1);
    const __m256d vln2_lo  = _mm256_set1_pd(0x1.473de6af278edp-34);

    const __m256d m_under  = _mm256_cmp_pd(x, vclamp, _CMP_GE_OQ);
    const __m256d xc       = _mm256_min_pd(_mm256_max_pd(x, vzero), vclamp);
    const __m256d z        = _mm256_sub_pd(vzero, xc);

    const __m256d n  = _mm256_round_pd(_mm256_mul_pd(z, vinv_ln2),
                                       _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    const __m256d rh = _mm256_fnmadd_pd(n, vln2_hi, z);
    const __m256d r  = _mm256_fnmadd_pd(n, vln2_lo, rh);
    const __m256d dr = _mm256_fnmadd_pd(n, vln2_lo, _mm256_sub_pd(rh, r));

    const __m256d r2 = _mm256_mul_pd(r, r);
    const __m256d r4 = _mm256_mul_pd(r2, r2);

    /* Keep the roundoff of 1+r and the range reduction in the small tail,
       then add that tail to 1+r only once. */
    const __m256d p01 = _mm256_add_pd(vone, r);
    const __m256d err = _mm256_fmadd_pd(p01, dr, _mm256_add_pd(_mm256_sub_pd(vone, p01), r));
    const __m256d p23 = _mm256_fmadd_pd(_mm256_set1_pd(0x1.5555555555555p-3), r,
                                        _mm256_set1_pd(0x1.0000000000000p-1));
    const __m256d p45 = _mm256_fmadd_pd(_mm256_set1_pd(0x1.1111111111111p-7), r,
                                        _mm256_set1_pd(0x1.5555555555555p-5));
    const __m256d p67 = _mm256_fmadd_pd(_mm256_set1_pd(0x1.a01a01a01a01ap-13), r,
                                        _mm256_set1_pd(0x1.6c16c16c16c17p-10));
    const __m256d p89 = _mm256_fmadd_pd(_mm256_set1_pd(0x1.71de3a556c734p-19), r,
                                        _mm256_set1_pd(0x1.a01a01a01a01ap-16));
    const __m256d p10 = _mm256_fmadd_pd(_mm256_set1_pd(0x1.ae64567f544e4p-26), r,
                                        _mm256_set1_pd(0x1.27e4fb7789f5cp-22));
    const __m256d p12 = _mm256_fmadd_pd(_mm256_set1_pd(0x1.6124613a86d09p-33), r,
                                        _mm256_set1_pd(0x1.1eed8eff8d898p-29));

    const __m256d q1 = _mm256_fmadd_pd(r2, p67, p45);
    const __m256d q2 = _mm256_fmadd_pd(r2, p10, p89);
    const __m256d s1 = _mm256_fmadd_pd(r4, p12, q2);
    const __m256d tail = _mm256_fmadd_pd(r2, _mm256_fmadd_pd(r4, s1, q1), p23);
    const __m256d poly = _mm256_add_pd(p01, _mm256_fmadd_pd(r2, tail, err));

    const __m128i ni32  = _mm256_cvtpd_epi32(n);
    const __m256i ni64  = _mm256_cvtepi32_epi64(ni32);
    const __m256i ebits = _mm256_slli_epi64(_mm256_add_epi64(ni64, _mm256_set1_epi64x(1023)), 52);
    const __m256d res   = _mm256_mul_pd(poly, _mm256_castsi256_pd(ebits));
    return _mm256_andnot_pd(m_under, res);
}

static inline __m256d rt2nd_step4_thin(__m256d inten, __m256d ap, __m256d ac,
                                       __m256d sp, __m256d sc, __m256d jp, __m256d jc,
                                       __m256d vhalf_ds, int use_jnu)
{
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d v1e_9 = _mm256_set1_pd(1.0e-9);
    const __m256d dtau  = _mm256_mul_pd(_mm256_add_pd(ap, ac), vhalf_ds);
    const __m256d tmax  = _mm256_mul_pd(
        use_jnu ? _mm256_add_pd(jp, jc) : _mm256_fmadd_pd(ap, sp, _mm256_mul_pd(ac, sc)),
        vhalf_ds);
    const __m256d q_lin = _mm256_mul_pd(_mm256_mul_pd(vhalf, dtau), _mm256_add_pd(sp, sc));
    const __m256d qdr   = _mm256_min_pd(
        _mm256_blendv_pd(tmax, q_lin, _mm256_cmp_pd(dtau, v1e_9, _CMP_GT_OQ)), tmax);
    return _mm256_fmadd_pd(_mm256_sub_pd(vone, dtau), inten, qdr);
}

static inline __m256d rt2nd_step4_taylor(__m256d inten, __m256d ap, __m256d ac,
                                         __m256d sp, __m256d sc, __m256d jp, __m256d jc,
                                         __m256d vhalf_ds, int use_jnu)
{
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d v1e_6 = _mm256_set1_pd(1.0e-6);
    const __m256d v1e_9 = _mm256_set1_pd(1.0e-9);
    const __m256d dtau  = _mm256_mul_pd(_mm256_add_pd(ap, ac), vhalf_ds);
    const __m256d tmax  = _mm256_mul_pd(
        use_jnu ? _mm256_add_pd(jp, jc) : _mm256_fmadd_pd(ap, sp, _mm256_mul_pd(ac, sc)),
        vhalf_ds);
    const __m256d m6    = _mm256_cmp_pd(dtau, v1e_6, _CMP_GT_OQ);

    __m256d bx = _mm256_fnmadd_pd(dtau, _mm256_set1_pd(0.0013888888888888889), _mm256_set1_pd(0.0083333333333333332));
    bx = _mm256_fnmadd_pd(dtau, bx, _mm256_set1_pd(0.041666666666666664));
    bx = _mm256_fnmadd_pd(dtau, bx, _mm256_set1_pd(0.16666666666666666));
    bx = _mm256_mul_pd(dtau, _mm256_fnmadd_pd(dtau, bx, vhalf));

    __m256d ax = _mm256_fnmadd_pd(dtau, _mm256_set1_pd(0.0069444444444444441), _mm256_set1_pd(0.033333333333333333));
    ax = _mm256_fnmadd_pd(dtau, ax, _mm256_set1_pd(0.125));
    ax = _mm256_fnmadd_pd(dtau, ax, _mm256_set1_pd(0.33333333333333331));
    ax = _mm256_mul_pd(dtau, _mm256_fnmadd_pd(dtau, ax, vhalf));

    const __m256d hdt = _mm256_mul_pd(vhalf, dtau);
    const __m256d xp  = _mm256_blendv_pd(_mm256_sub_pd(vone, dtau), _mm256_sub_pd(vone, _mm256_add_pd(ax, bx)), m6);
    bx = _mm256_blendv_pd(hdt, bx, m6);
    ax = _mm256_blendv_pd(hdt, ax, m6);

    const __m256d q_ab = _mm256_fmadd_pd(ax, sp, _mm256_mul_pd(bx, sc));
    const __m256d qdr  = _mm256_min_pd(
        _mm256_blendv_pd(tmax, q_ab, _mm256_cmp_pd(dtau, v1e_9, _CMP_GT_OQ)), tmax);
    return _mm256_fmadd_pd(xp, inten, qdr);
}

static inline __m256d rt2nd_step4_general(__m256d inten, __m256d ap, __m256d ac,
                                          __m256d sp, __m256d sc, __m256d jp, __m256d jc,
                                          __m256d vhalf_ds, int use_jnu)
{
    const __m256d dtau = _mm256_mul_pd(_mm256_add_pd(ap, ac), vhalf_ds);
    const __m256d m3 = _mm256_cmp_pd(dtau, _mm256_set1_pd(1.0e-3), _CMP_GT_OQ);
    const int m_gt1e3 = _mm256_movemask_pd(m3);
    if (m_gt1e3 == 0) {
        const int m_gt1e6 = _mm256_movemask_pd(_mm256_cmp_pd(dtau, _mm256_set1_pd(1.0e-6), _CMP_GT_OQ));
        if (m_gt1e6 == 0) {
            if (!use_jnu) {
                const int m_nz = _mm256_movemask_pd(_mm256_cmp_pd(dtau, _mm256_setzero_pd(), _CMP_GT_OQ));
                if (m_nz == 0) return inten;
            }
            return rt2nd_step4_thin(inten, ap, ac, sp, sc, jp, jc, vhalf_ds, use_jnu);
        }
        return rt2nd_step4_taylor(inten, ap, ac, sp, sc, jp, jc, vhalf_ds, use_jnu);
    }
    const __m256d vone = _mm256_set1_pd(1.0);
    const __m256d tmax = _mm256_mul_pd(
        use_jnu ? _mm256_add_pd(jp, jc) : _mm256_fmadd_pd(ap, sp, _mm256_mul_pd(ac, sc)),
        vhalf_ds);
    if (_mm256_movemask_pd(_mm256_cmp_pd(dtau, _mm256_set1_pd(710.0), _CMP_GT_OQ)) == 15) {
        const __m256d bx = _mm256_div_pd(_mm256_sub_pd(dtau, vone), dtau);
        const __m256d ax = _mm256_sub_pd(vone, bx);
        return _mm256_min_pd(_mm256_fmadd_pd(ax, sp, _mm256_mul_pd(bx, sc)), tmax);
    }
    const __m256d xp    = exp_neg_avx2_pd(dtau);
    const __m256d e0    = _mm256_sub_pd(vone, xp);
    const __m256d e1    = _mm256_sub_pd(dtau, e0);
    const __m256d dsafe = _mm256_max_pd(dtau, _mm256_set1_pd(1.0e-30));
    const __m256d bx    = _mm256_div_pd(e1, dsafe);
    const __m256d ax    = _mm256_sub_pd(e0, bx);
    const __m256d qdr   = _mm256_min_pd(_mm256_fmadd_pd(ax, sp, _mm256_mul_pd(bx, sc)), tmax);
    const __m256d result = _mm256_fmadd_pd(xp, inten, qdr);
    if (m_gt1e3 == 15) return result;

    /* Avoid cancellation in dtau - (1 - exp(-dtau)) for each thin lane.
       Mask thick lanes out of the polynomial to avoid overflow. */
    const __m256d thin = rt2nd_step4_taylor(inten, ap, ac, sp, sc, jp, jc,
                                            _mm256_andnot_pd(m3, vhalf_ds), use_jnu);
    return _mm256_blendv_pd(thin, result, m3);
}
#endif

static inline double rt2nd_step1_scalar(double inten, double ap, double ac,
                                        double sp, double sc, double jp, double jc,
                                        double half_ds, int use_jnu)
{
    const double dtau = (ap + ac) * half_ds;
    const double tmax = (use_jnu ? (jp + jc) : (ap * sp + ac * sc)) * half_ds;
    double ax, bx, xp;
    if (dtau > 1.0e-3) {
        xp = (dtau > 709.0) ? 0.0 : exp(-dtau);
        const double e0 = 1.0 - xp;
        const double e1 = dtau - e0;
        bx = e1 / dtau;
        ax = e0 - bx;
    } else if (dtau > 1.0e-6) {
        /* Match rt2nd_step4_taylor on builds without the SIMD kernels. */
        bx = dtau * (0.5 - dtau*(1./6 - dtau*(1./24 - dtau*(1./120 - dtau*(1./720)))));
        ax = dtau * (0.5 - dtau*(1./3 - dtau*(1./8  - dtau*(1./30  - dtau*(1./144)))));
        xp = 1.0 - (ax + bx);
    } else {
        ax = 0.5 * dtau;
        bx = 0.5 * dtau;
        xp = 1.0 - dtau;
    }
    double qdr = (dtau > 1.0e-9) ? (ax * sp + bx * sc) : tmax;
    if (qdr > tmax) qdr = tmax;
    return xp * inten + qdr;
}

static inline void rt2nd_fused2v_core_avx2(
    int nf, int interp_jnu, double half_ds, double dtau_max_seg,
    double w1, double w2,
    const double * __restrict vsnu1, const double * __restrict vsnu2,
    const double * __restrict vanu1, const double * __restrict vanu2,
    const double * __restrict snu_p, const double * __restrict anu_p,
    const double * __restrict jnu_p,
    double * __restrict snu_c, double * __restrict anu_c, double * __restrict jnu_c,
    double * __restrict intens)
{
    int k = 0;
#if RADMC_AVX2
    const __m256d vw1   = _mm256_set1_pd(w1);
    const __m256d vw2   = _mm256_set1_pd(w2);
    const __m256d vhds  = _mm256_set1_pd(half_ds);
    const __m256d veps  = _mm256_set1_pd(1.0e-99);
    const __m256d vzero = _mm256_setzero_pd();
    if (interp_jnu) {
        if (dtau_max_seg <= 1.0e-6) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k)));
                const __m256d jc = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k)));
                const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(jnu_c + k, jc);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d jp = _mm256_loadu_pd(jnu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_thin(in, ap, ac, sp, sc, jp, jc, vhds, 1));
            }
        } else if (dtau_max_seg <= 1.0e-3) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k)));
                const __m256d jc = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k)));
                const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(jnu_c + k, jc);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d jp = _mm256_loadu_pd(jnu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_taylor(in, ap, ac, sp, sc, jp, jc, vhds, 1));
            }
        } else {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k)));
                const __m256d jc = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k)));
                const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(jnu_c + k, jc);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d jp = _mm256_loadu_pd(jnu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_general(in, ap, ac, sp, sc, jp, jc, vhds, 1));
            }
        }
    } else {
        if (dtau_max_seg <= 1.0e-6) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k)));
                const __m256d sc = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k)));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_thin(in, ap, ac, sp, sc, vzero, vzero, vhds, 0));
            }
        } else if (dtau_max_seg <= 1.0e-3) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k)));
                const __m256d sc = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k)));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_taylor(in, ap, ac, sp, sc, vzero, vzero, vhds, 0));
            }
        } else {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k)));
                const __m256d sc = _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k),
                                                   _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k)));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_general(in, ap, ac, sp, sc, vzero, vzero, vhds, 0));
            }
        }
    }
    if (k < nf) {
        const int rem = nf - k;
        double ap_t[4] = {0,0,0,0}, ac_t[4] = {0,0,0,0};
        double sp_t[4] = {0,0,0,0}, sc_t[4] = {0,0,0,0};
        double jp_t[4] = {0,0,0,0}, jc_t[4] = {0,0,0,0}, in_t[4] = {0,0,0,0};
        for (int r = 0; r < rem; ++r) {
            const int idx = k + r;
            const double acv = w1 * vanu1[idx] + w2 * vanu2[idx];
            const double vv  = w1 * vsnu1[idx] + w2 * vsnu2[idx];
            anu_c[idx] = acv; ac_t[r] = acv; ap_t[r] = anu_p[idx]; in_t[r] = intens[idx];
            if (interp_jnu) {
                const double scv = vv / (acv + 1.0e-99);
                jnu_c[idx] = vv; snu_c[idx] = scv;
                jc_t[r] = vv; jp_t[r] = jnu_p[idx]; sc_t[r] = scv; sp_t[r] = snu_p[idx];
            } else {
                snu_c[idx] = vv; sc_t[r] = vv; sp_t[r] = snu_p[idx];
            }
        }
        const __m256d res = rt2nd_step4_general(
            _mm256_loadu_pd(in_t), _mm256_loadu_pd(ap_t), _mm256_loadu_pd(ac_t),
            _mm256_loadu_pd(sp_t), _mm256_loadu_pd(sc_t), _mm256_loadu_pd(jp_t),
            _mm256_loadu_pd(jc_t), vhds, interp_jnu);
        _mm256_storeu_pd(in_t, res);
        for (int r = 0; r < rem; ++r) intens[k + r] = in_t[r];
        return;
    }
#endif
    for (; k < nf; ++k) {
        const double ac = w1 * vanu1[k] + w2 * vanu2[k];
        const double v  = w1 * vsnu1[k] + w2 * vsnu2[k];
        anu_c[k] = ac;
        if (interp_jnu) {
            const double sc = v / (ac + 1.0e-99);
            jnu_c[k]  = v;
            snu_c[k]  = sc;
            intens[k] = rt2nd_step1_scalar(intens[k], anu_p[k], ac, snu_p[k], sc, jnu_p[k], v, half_ds, 1);
        } else {
            snu_c[k]  = v;
            intens[k] = rt2nd_step1_scalar(intens[k], anu_p[k], ac, snu_p[k], v, 0.0, 0.0, half_ds, 0);
        }
    }
}

void radmc_rt2nd_fused2v_avx2(
    int nf, int interp_jnu, double half_ds, double dtau_max_seg,
    double w1, double w2,
    const double * __restrict vsnu1, const double * __restrict vsnu2,
    const double * __restrict vanu1, const double * __restrict vanu2,
    const double * __restrict snu_p, const double * __restrict anu_p,
    const double * __restrict jnu_p,
    double * __restrict snu_c, double * __restrict anu_c, double * __restrict jnu_c,
    double * __restrict intens)
{
    rt2nd_fused2v_core_avx2(nf, interp_jnu, half_ds, dtau_max_seg, w1, w2,
        vsnu1, vsnu2, vanu1, vanu2, snu_p, anu_p, jnu_p, snu_c, anu_c, jnu_c, intens);
}

static inline void rt2nd_fused4v_core_avx2(
    int nf, int interp_jnu, double half_ds, double dtau_max_seg,
    double w1, double w2, double w3, double w4,
    const double * __restrict vsnu1, const double * __restrict vsnu2,
    const double * __restrict vsnu3, const double * __restrict vsnu4,
    const double * __restrict vanu1, const double * __restrict vanu2,
    const double * __restrict vanu3, const double * __restrict vanu4,
    const double * __restrict snu_p, const double * __restrict anu_p,
    const double * __restrict jnu_p,
    double * __restrict snu_c, double * __restrict anu_c, double * __restrict jnu_c,
    double * __restrict intens)
{
    int k = 0;
#if RADMC_AVX2
    const __m256d vw1   = _mm256_set1_pd(w1);
    const __m256d vw2   = _mm256_set1_pd(w2);
    const __m256d vw3   = _mm256_set1_pd(w3);
    const __m256d vw4   = _mm256_set1_pd(w4);
    const __m256d vhds  = _mm256_set1_pd(half_ds);
    const __m256d veps  = _mm256_set1_pd(1.0e-99);
    const __m256d vzero = _mm256_setzero_pd();
    if (interp_jnu) {
        if (dtau_max_seg <= 1.0e-6) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vanu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vanu4 + k))));
                const __m256d jc = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vsnu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vsnu4 + k))));
                const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(jnu_c + k, jc);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d jp = _mm256_loadu_pd(jnu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_thin(in, ap, ac, sp, sc, jp, jc, vhds, 1));
            }
        } else if (dtau_max_seg <= 1.0e-3) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vanu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vanu4 + k))));
                const __m256d jc = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vsnu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vsnu4 + k))));
                const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(jnu_c + k, jc);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d jp = _mm256_loadu_pd(jnu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_taylor(in, ap, ac, sp, sc, jp, jc, vhds, 1));
            }
        } else {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vanu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vanu4 + k))));
                const __m256d jc = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vsnu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vsnu4 + k))));
                const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(jnu_c + k, jc);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d jp = _mm256_loadu_pd(jnu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_general(in, ap, ac, sp, sc, jp, jc, vhds, 1));
            }
        }
    } else {
        if (dtau_max_seg <= 1.0e-6) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vanu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vanu4 + k))));
                const __m256d sc = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vsnu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vsnu4 + k))));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_thin(in, ap, ac, sp, sc, vzero, vzero, vhds, 0));
            }
        } else if (dtau_max_seg <= 1.0e-3) {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vanu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vanu4 + k))));
                const __m256d sc = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vsnu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vsnu4 + k))));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_taylor(in, ap, ac, sp, sc, vzero, vzero, vhds, 0));
            }
        } else {
            for (; k + 4 <= nf; k += 4) {
                const __m256d ac = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vanu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vanu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vanu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vanu4 + k))));
                const __m256d sc = _mm256_add_pd(
                    _mm256_fmadd_pd(vw1, _mm256_loadu_pd(vsnu1 + k), _mm256_mul_pd(vw2, _mm256_loadu_pd(vsnu2 + k))),
                    _mm256_fmadd_pd(vw3, _mm256_loadu_pd(vsnu3 + k), _mm256_mul_pd(vw4, _mm256_loadu_pd(vsnu4 + k))));
                _mm256_storeu_pd(anu_c + k, ac);
                _mm256_storeu_pd(snu_c + k, sc);
                const __m256d ap = _mm256_loadu_pd(anu_p + k);
                const __m256d sp = _mm256_loadu_pd(snu_p + k);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, rt2nd_step4_general(in, ap, ac, sp, sc, vzero, vzero, vhds, 0));
            }
        }
    }
    if (k < nf) {
        const int rem = nf - k;
        double ap_t[4] = {0,0,0,0}, ac_t[4] = {0,0,0,0};
        double sp_t[4] = {0,0,0,0}, sc_t[4] = {0,0,0,0};
        double jp_t[4] = {0,0,0,0}, jc_t[4] = {0,0,0,0}, in_t[4] = {0,0,0,0};
        for (int r = 0; r < rem; ++r) {
            const int idx = k + r;
            const double acv = w1 * vanu1[idx] + w2 * vanu2[idx] + w3 * vanu3[idx] + w4 * vanu4[idx];
            const double vv  = w1 * vsnu1[idx] + w2 * vsnu2[idx] + w3 * vsnu3[idx] + w4 * vsnu4[idx];
            anu_c[idx] = acv; ac_t[r] = acv; ap_t[r] = anu_p[idx]; in_t[r] = intens[idx];
            if (interp_jnu) {
                const double scv = vv / (acv + 1.0e-99);
                jnu_c[idx] = vv; snu_c[idx] = scv;
                jc_t[r] = vv; jp_t[r] = jnu_p[idx]; sc_t[r] = scv; sp_t[r] = snu_p[idx];
            } else {
                snu_c[idx] = vv; sc_t[r] = vv; sp_t[r] = snu_p[idx];
            }
        }
        const __m256d res = rt2nd_step4_general(
            _mm256_loadu_pd(in_t), _mm256_loadu_pd(ap_t), _mm256_loadu_pd(ac_t),
            _mm256_loadu_pd(sp_t), _mm256_loadu_pd(sc_t), _mm256_loadu_pd(jp_t),
            _mm256_loadu_pd(jc_t), vhds, interp_jnu);
        _mm256_storeu_pd(in_t, res);
        for (int r = 0; r < rem; ++r) intens[k + r] = in_t[r];
        return;
    }
#endif
    for (; k < nf; ++k) {
        const double ac = w1 * vanu1[k] + w2 * vanu2[k] + w3 * vanu3[k] + w4 * vanu4[k];
        const double v  = w1 * vsnu1[k] + w2 * vsnu2[k] + w3 * vsnu3[k] + w4 * vsnu4[k];
        anu_c[k] = ac;
        if (interp_jnu) {
            const double sc = v / (ac + 1.0e-99);
            jnu_c[k]  = v;
            snu_c[k]  = sc;
            intens[k] = rt2nd_step1_scalar(intens[k], anu_p[k], ac, snu_p[k], sc, jnu_p[k], v, half_ds, 1);
        } else {
            snu_c[k]  = v;
            intens[k] = rt2nd_step1_scalar(intens[k], anu_p[k], ac, snu_p[k], v, 0.0, 0.0, half_ds, 0);
        }
    }
}

void radmc_rt2nd_fused4v_avx2(
    int nf, int interp_jnu, double half_ds, double dtau_max_seg,
    double w1, double w2, double w3, double w4,
    const double * __restrict vsnu1, const double * __restrict vsnu2,
    const double * __restrict vsnu3, const double * __restrict vsnu4,
    const double * __restrict vanu1, const double * __restrict vanu2,
    const double * __restrict vanu3, const double * __restrict vanu4,
    const double * __restrict snu_p, const double * __restrict anu_p,
    const double * __restrict jnu_p,
    double * __restrict snu_c, double * __restrict anu_c, double * __restrict jnu_c,
    double * __restrict intens)
{
    rt2nd_fused4v_core_avx2(nf, interp_jnu, half_ds, dtau_max_seg, w1, w2, w3, w4,
        vsnu1, vsnu2, vsnu3, vsnu4, vanu1, vanu2, vanu3, vanu4,
        snu_p, anu_p, jnu_p, snu_c, anu_c, jnu_c, intens);
}

/* ============================================================================
 * Zero-spill C/AVX2 1st-order cached multi-wavelength RT step
 * (replaces 16-channel two-pass Fortran loop + libmvec _ZGVdN4v_exp calls
 *  with single-pass inline 53-bit exp_neg_avx2_pd + zero-libm AVX2 tail).
 * ============================================================================ */
static inline void rt1st_cached_core_avx2(
    int nf, double ds, double xp_max,
    const double * __restrict alp,
    const double * __restrict src,
    double * __restrict intens)
{
    int k = 0;
#if RADMC_AVX2
    const __m256d vds   = _mm256_set1_pd(ds);
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d vc3   = _mm256_set1_pd(0.16666666666666666);
    const __m256d vc4   = _mm256_set1_pd(0.041666666666666664);

    if (xp_max <= 1.0e-4) {
        for (; k + 8 <= nf; k += 8) {
            const __m256d xp0 = _mm256_mul_pd(_mm256_loadu_pd(alp + k), vds);
            const __m256d xp1 = _mm256_mul_pd(_mm256_loadu_pd(alp + k + 4), vds);
            const __m256d p0  = _mm256_fnmadd_pd(xp0, vc4, vc3);
            const __m256d p1  = _mm256_fnmadd_pd(xp1, vc4, vc3);
            const __m256d q0  = _mm256_fnmadd_pd(xp0, p0, vhalf);
            const __m256d q1  = _mm256_fnmadd_pd(xp1, p1, vhalf);
            const __m256d r0  = _mm256_fnmadd_pd(xp0, q0, vone);
            const __m256d r1  = _mm256_fnmadd_pd(xp1, q1, vone);
            const __m256d ex0 = _mm256_fnmadd_pd(xp0, r0, vone);
            const __m256d ex1 = _mm256_fnmadd_pd(xp1, r1, vone);
            const __m256d in0 = _mm256_loadu_pd(intens + k);
            const __m256d in1 = _mm256_loadu_pd(intens + k + 4);
            const __m256d sc0 = _mm256_loadu_pd(src + k);
            const __m256d sc1 = _mm256_loadu_pd(src + k + 4);
            _mm256_storeu_pd(intens + k,     _mm256_fmadd_pd(ex0, in0, _mm256_mul_pd(xp0, sc0)));
            _mm256_storeu_pd(intens + k + 4, _mm256_fmadd_pd(ex1, in1, _mm256_mul_pd(xp1, sc1)));
        }
        for (; k + 4 <= nf; k += 4) {
            const __m256d xp = _mm256_mul_pd(_mm256_loadu_pd(alp + k), vds);
            const __m256d p  = _mm256_fnmadd_pd(xp, vc4, vc3);
            const __m256d q  = _mm256_fnmadd_pd(xp, p, vhalf);
            const __m256d r  = _mm256_fnmadd_pd(xp, q, vone);
            const __m256d ex = _mm256_fnmadd_pd(xp, r, vone);
            const __m256d in = _mm256_loadu_pd(intens + k);
            const __m256d sc = _mm256_loadu_pd(src + k);
            _mm256_storeu_pd(intens + k, _mm256_fmadd_pd(ex, in, _mm256_mul_pd(xp, sc)));
        }
        for (; k < nf; ++k) {
            const double xp   = alp[k] * ds;
            const double ex_v = 1.0 - xp * (1.0 - xp * (0.5 - xp * (0.16666666666666666 - xp * 0.041666666666666664)));
            intens[k] = ex_v * intens[k] + xp * src[k];
        }
        return;
    } else {
        const __m256d v1e_4 = _mm256_set1_pd(1.0e-4);
        const __m256d v700  = _mm256_set1_pd(700.0);
        for (; k + 4 <= nf; k += 4) {
            const __m256d xp = _mm256_mul_pd(_mm256_loadu_pd(alp + k), vds);
            const __m256d sc = _mm256_loadu_pd(src + k);
            const int m_gt1e4 = _mm256_movemask_pd(_mm256_cmp_pd(xp, v1e_4, _CMP_GT_OQ));
            if (m_gt1e4 == 0) {
                const __m256d p  = _mm256_fnmadd_pd(xp, vc4, vc3);
                const __m256d q  = _mm256_fnmadd_pd(xp, p, vhalf);
                const __m256d r  = _mm256_fnmadd_pd(xp, q, vone);
                const __m256d ex = _mm256_fnmadd_pd(xp, r, vone);
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, _mm256_fmadd_pd(ex, in, _mm256_mul_pd(xp, sc)));
            } else if (_mm256_movemask_pd(_mm256_cmp_pd(xp, v700, _CMP_GT_OQ)) == 15) {
                _mm256_storeu_pd(intens + k, sc);
            } else {
                const __m256d m_big = _mm256_cmp_pd(xp, v700, _CMP_GT_OQ);
                const __m256d m_sm  = _mm256_cmp_pd(xp, v1e_4, _CMP_LE_OQ);
                __m256d ex_v  = _mm256_andnot_pd(m_big, exp_neg_avx2_pd(xp));
                __m256d ex1_v = _mm256_sub_pd(vone, ex_v);
                if (m_gt1e4 != 15) {
                    const __m256d p  = _mm256_fnmadd_pd(xp, vc4, vc3);
                    const __m256d q  = _mm256_fnmadd_pd(xp, p, vhalf);
                    const __m256d r  = _mm256_fnmadd_pd(xp, q, vone);
                    const __m256d es = _mm256_fnmadd_pd(xp, r, vone);
                    ex_v  = _mm256_blendv_pd(ex_v, es, m_sm);
                    ex1_v = _mm256_blendv_pd(ex1_v, xp, m_sm);
                }
                const __m256d in = _mm256_loadu_pd(intens + k);
                _mm256_storeu_pd(intens + k, _mm256_fmadd_pd(ex_v, in, _mm256_mul_pd(ex1_v, sc)));
            }
        }
        if (k < nf) {
            const int rem = nf - k;
            double xp_t[4] = {0,0,0,0}, sc_t[4] = {0,0,0,0}, in_t[4] = {0,0,0,0};
            for (int r = 0; r < rem; ++r) {
                xp_t[r] = alp[k + r] * ds; sc_t[r] = src[k + r]; in_t[r] = intens[k + r];
            }
            const __m256d xp = _mm256_loadu_pd(xp_t);
            const __m256d sc = _mm256_loadu_pd(sc_t);
            const __m256d in = _mm256_loadu_pd(in_t);
            const __m256d m_big = _mm256_cmp_pd(xp, v700, _CMP_GT_OQ);
            const __m256d m_sm  = _mm256_cmp_pd(xp, v1e_4, _CMP_LE_OQ);
            __m256d ex_v  = _mm256_andnot_pd(m_big, exp_neg_avx2_pd(xp));
            __m256d ex1_v = _mm256_sub_pd(vone, ex_v);
            const __m256d p  = _mm256_fnmadd_pd(xp, vc4, vc3);
            const __m256d q  = _mm256_fnmadd_pd(xp, p, vhalf);
            const __m256d r  = _mm256_fnmadd_pd(xp, q, vone);
            const __m256d es = _mm256_fnmadd_pd(xp, r, vone);
            ex_v  = _mm256_blendv_pd(ex_v, es, m_sm);
            ex1_v = _mm256_blendv_pd(ex1_v, xp, m_sm);
            _mm256_storeu_pd(in_t, _mm256_fmadd_pd(ex_v, in, _mm256_mul_pd(ex1_v, sc)));
            for (int r = 0; r < rem; ++r) intens[k + r] = in_t[r];
            return;
        }
    }
#endif
    for (; k < nf; ++k) {
        const double xp = alp[k] * ds;
        double ex_v, ex1_v;
        if (xp > 1.0e-4) {
            if (xp > 700.0) { ex_v = 0.0; ex1_v = 1.0; }
            else            { ex_v = exp(-xp); ex1_v = 1.0 - ex_v; }
        } else {
            ex1_v = xp;
            ex_v  = 1.0 - xp * (1.0 - xp * (0.5 - xp * (0.16666666666666666 - xp * 0.041666666666666664)));
        }
        intens[k] = ex_v * intens[k] + ex1_v * src[k];
    }
}

void radmc_rt1st_cached_avx2(
    int nf, double ds, double xp_max,
    const double * __restrict alp,
    const double * __restrict src,
    double * __restrict intens)
{
    rt1st_cached_core_avx2(nf, ds, xp_max, alp, src, intens);
}


/* ============================================================================
 * 4-ray AVX2 single-wavelength cached camera ray-tracers
 *   1. radmc_cam_trace4_spher2d_avx2  (regular 2D spherical: image & tausurf)
 *   2. radmc_cam_trace4_cart_reg_avx2 (regular 3D Cartesian: localobs_img, etc.)
 *   3. radmc_cam_trace4_cart_amr_avx2 (flat Cartesian AMR octree: amr_img1)
 * ============================================================================ */

#if RADMC_AVX2
static inline __m256d mask4_from_bits(int mask)
{
    return _mm256_castsi256_pd(_mm256_set_epi64x(
        (mask & 8) ? -1LL : 0LL,
        (mask & 4) ? -1LL : 0LL,
        (mask & 2) ? -1LL : 0LL,
        (mask & 1) ? -1LL : 0LL));
}

static inline __m256d cam4_rt1st_avx2(
    __m256d vds, __m256d valp, __m256d vsrc, __m256d vint, __m256d m_act)
{
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d vxp   = _mm256_and_pd(m_act, _mm256_mul_pd(valp, vds));
    if (_mm256_movemask_pd(_mm256_cmp_pd(vxp, vzero, _CMP_GT_OQ)) == 0) {
        return vint;
    }
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d v1e_4 = _mm256_set1_pd(1.0e-4);
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d vc3   = _mm256_set1_pd(0.16666666666666666);
    const __m256d vc4   = _mm256_set1_pd(0.041666666666666664);

    const int gt1e4 = _mm256_movemask_pd(_mm256_cmp_pd(vxp, v1e_4, _CMP_GT_OQ));
    __m256d vnew;
    if (gt1e4 == 0) {
        const __m256d p  = _mm256_fnmadd_pd(vxp, vc4, vc3);
        const __m256d q  = _mm256_fnmadd_pd(vxp, p, vhalf);
        const __m256d r  = _mm256_fnmadd_pd(vxp, q, vone);
        const __m256d ex = _mm256_fnmadd_pd(vxp, r, vone);
        vnew = _mm256_fmadd_pd(ex, vint, _mm256_mul_pd(vxp, vsrc));
    } else {
        const __m256d v700  = _mm256_set1_pd(700.0);
        const __m256d m_big = _mm256_cmp_pd(vxp, v700, _CMP_GT_OQ);
        const __m256d m_sm  = _mm256_cmp_pd(vxp, v1e_4, _CMP_LE_OQ);
        __m256d ex_v  = _mm256_andnot_pd(m_big, exp_neg_avx2_pd(vxp));
        __m256d ex1_v = _mm256_sub_pd(vone, ex_v);
        if (gt1e4 != 15) {
            const __m256d p  = _mm256_fnmadd_pd(vxp, vc4, vc3);
            const __m256d q  = _mm256_fnmadd_pd(vxp, p, vhalf);
            const __m256d r  = _mm256_fnmadd_pd(vxp, q, vone);
            const __m256d es = _mm256_fnmadd_pd(vxp, r, vone);
            ex_v  = _mm256_blendv_pd(ex_v, es, m_sm);
            ex1_v = _mm256_blendv_pd(ex1_v, vxp, m_sm);
        }
        vnew = _mm256_fmadd_pd(ex_v, vint, _mm256_mul_pd(ex1_v, vsrc));
    }
    return _mm256_blendv_pd(vint, vnew, m_act);
}

static inline void cam4_rt1st_stokes4_avx2(
    __m256d vds, __m256d valp, __m256d m_act, int amask,
    int ic0, int ic1, int ic2, int ic3,
    const double * __restrict src4,
    __m256d *vst0, __m256d *vst1, __m256d *vst2, __m256d *vst3)
{
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d vxp   = _mm256_and_pd(m_act, _mm256_mul_pd(valp, vds));
    const int pos_bits  = _mm256_movemask_pd(_mm256_cmp_pd(vxp, vzero, _CMP_GT_OQ));
    if (pos_bits == 0) return;

    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d v1e_4 = _mm256_set1_pd(1.0e-4);
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d vc3   = _mm256_set1_pd(0.16666666666666666);
    const __m256d vc4   = _mm256_set1_pd(0.041666666666666664);
    const int gt1e4     = _mm256_movemask_pd(_mm256_cmp_pd(vxp, v1e_4, _CMP_GT_OQ));
    __m256d ex_v, ex1_v;
    if (gt1e4 == 0) {
        const __m256d p = _mm256_fnmadd_pd(vxp, vc4, vc3);
        const __m256d q = _mm256_fnmadd_pd(vxp, p, vhalf);
        const __m256d r = _mm256_fnmadd_pd(vxp, q, vone);
        ex_v  = _mm256_fnmadd_pd(vxp, r, vone);
        ex1_v = vxp;
    } else {
        const __m256d v700  = _mm256_set1_pd(700.0);
        const __m256d m_big = _mm256_cmp_pd(vxp, v700, _CMP_GT_OQ);
        const __m256d m_sm  = _mm256_cmp_pd(vxp, v1e_4, _CMP_LE_OQ);
        ex_v  = _mm256_andnot_pd(m_big, exp_neg_avx2_pd(vxp));
        ex1_v = _mm256_sub_pd(vone, ex_v);
        if (gt1e4 != 15) {
            const __m256d p  = _mm256_fnmadd_pd(vxp, vc4, vc3);
            const __m256d q  = _mm256_fnmadd_pd(vxp, p, vhalf);
            const __m256d r  = _mm256_fnmadd_pd(vxp, q, vone);
            const __m256d es = _mm256_fnmadd_pd(vxp, r, vone);
            ex_v  = _mm256_blendv_pd(ex_v, es, m_sm);
            ex1_v = _mm256_blendv_pd(ex1_v, vxp, m_sm);
        }
    }
    const __m128d ex_lo  = _mm256_castpd256_pd128(ex_v);
    const __m128d ex_hi  = _mm256_extractf128_pd(ex_v, 1);
    const __m128d ex1_lo = _mm256_castpd256_pd128(ex1_v);
    const __m128d ex1_hi = _mm256_extractf128_pd(ex1_v, 1);
    const int up = pos_bits & amask;
    if (up & 1) *vst0 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(ex1_lo),
        _mm256_loadu_pd(src4 + (size_t)(ic0 - 1) * 4), _mm256_mul_pd(_mm256_broadcastsd_pd(ex_lo), *vst0));
    if (up & 2) *vst1 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(_mm_unpackhi_pd(ex1_lo, ex1_lo)),
        _mm256_loadu_pd(src4 + (size_t)(ic1 - 1) * 4), _mm256_mul_pd(_mm256_broadcastsd_pd(_mm_unpackhi_pd(ex_lo, ex_lo)), *vst1));
    if (up & 4) *vst2 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(ex1_hi),
        _mm256_loadu_pd(src4 + (size_t)(ic2 - 1) * 4), _mm256_mul_pd(_mm256_broadcastsd_pd(ex_hi), *vst2));
    if (up & 8) *vst3 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(_mm_unpackhi_pd(ex1_hi, ex1_hi)),
        _mm256_loadu_pd(src4 + (size_t)(ic3 - 1) * 4), _mm256_mul_pd(_mm256_broadcastsd_pd(_mm_unpackhi_pd(ex_hi, ex_hi)), *vst3));
}
#endif

int radmc_cam_trace4_spher2d_avx2(
    int nx, int ny, int mirror_eq, int active_mask, int mode, int do_celldxmin,
    double refine_thresh, double refine_crit, double rin2, double cav_dx,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    const double * __restrict sph_rc,
    const double * __restrict sph_dumr,
    const double * __restrict sph_tht,
    const double * __restrict sph_thp,
    const double * __restrict alp,
    const double * __restrict src,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    double * __restrict dsend,
    double * __restrict intens,
    double * __restrict celldxmin,
    double * __restrict taustop,
    double * __restrict xstop, double * __restrict ystop, double * __restrict zstop,
    int * __restrict ix, int * __restrict iy, int * __restrict icell,
    int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;
#if RADMC_AVX2
    const double margin_small = 5.0e-12;
    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vone   = _mm256_set1_pd(1.0);
    const __m256d vtwo   = _mm256_set1_pd(2.0);
    const __m256d v1e50  = _mm256_set1_pd(1.0e50);
    const __m256d vabsm  = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7fffffffffffffffLL));
    const __m256d vthr   = _mm256_set1_pd(refine_thresh);
    const __m256d vcrit  = _mm256_set1_pd(refine_crit);

    int amask = active_mask & 15;
    if (amask == 0) return 0;

    __m256d m_act  = mask4_from_bits(amask);
    __m256d vx     = _mm256_loadu_pd(rx);
    __m256d vy     = _mm256_loadu_pd(ry);
    __m256d vz     = _mm256_loadu_pd(rz);
    const __m256d vdx   = _mm256_loadu_pd(rdx);
    const __m256d vdy   = _mm256_loadu_pd(rdy);
    __m256d vdz         = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    __m256d vdsend = _mm256_loadu_pd(dsend);
    __m256d vint   = (mode != 2) ? _mm256_loadu_pd(intens) : vzero;
    __m256d vst0   = (mode == 2) ? _mm256_loadu_pd(intens +  0) : vzero;
    __m256d vst1   = (mode == 2) ? _mm256_loadu_pd(intens +  4) : vzero;
    __m256d vst2   = (mode == 2) ? _mm256_loadu_pd(intens +  8) : vzero;
    __m256d vst3   = (mode == 2) ? _mm256_loadu_pd(intens + 12) : vzero;
    __m256d vcdx   = do_celldxmin ? _mm256_loadu_pd(celldxmin) : _mm256_set1_pd(1.0e99);
    __m256d vtstop = (mode == 1) ? _mm256_loadu_pd(taustop) : _mm256_set1_pd(1.0e91);
    const __m256d vaz   = _mm256_and_pd(vdz, vabsm);
    const __m256d v1maz = _mm256_sub_pd(vone, vaz);

    int ix_a[4] = { ix[0], ix[1], ix[2], ix[3] };
    int iy_a[4] = { iy[0], iy[1], iy[2], iy[3] };
    int ic_a[4] = { icell[0], icell[1], icell[2], icell[3] };

    for (int step = 0; step < 100000; ++step) {
        const int ix0 = (amask & 1) ? ix_a[0] : 1;
        const int ix1 = (amask & 2) ? ix_a[1] : 1;
        const int ix2 = (amask & 4) ? ix_a[2] : 1;
        const int ix3 = (amask & 8) ? ix_a[3] : 1;
        const int iy0 = (amask & 1) ? iy_a[0] : 1;
        const int iy1 = (amask & 2) ? iy_a[1] : 1;
        const int iy2 = (amask & 4) ? iy_a[2] : 1;
        const int iy3 = (amask & 8) ? iy_a[3] : 1;
        const int ic0 = (amask & 1) ? ic_a[0] : 1;
        const int ic1 = (amask & 2) ? ic_a[1] : 1;
        const int ic2 = (amask & 4) ? ic_a[2] : 1;
        const int ic3 = (amask & 8) ? ic_a[3] : 1;

        /* 1. Geometry invariants */
        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        /* 2. Radial spheres */
        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4] = {
            (hit_in_bits & 1) ? 1 : 2,
            (hit_in_bits & 2) ? 1 : 2,
            (hit_in_bits & 4) ? 1 : 2,
            (hit_in_bits & 8) ? 1 : 2
        };

        /* 3. Theta cones (4x4 transpose) */
        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);
        const int tq_arr[4] = { topq[iy0 - 1], topq[iy1 - 1], topq[iy2 - 1], topq[iy3 - 1] };

        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits  = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq   = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) {
                    if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
                }
            }
        }

        /* 3b. Cone 1 */
        {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(
                    _mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ),
                    _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(
                    _mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ),
                    _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));
            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) {
                        if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                    }
                }
            }
        }

        /* 3c. Cone 2 */
        if (ct2_zero_bits != 15) {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(
                m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(
                    _mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ),
                    _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(
                _mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(
                    _mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ),
                    _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));
            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) {
                        if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                    }
                }
            }
        }

        /* 4. Check dsend arrival */
        const __m256d m_end = _mm256_and_pd(m_act, _mm256_cmp_pd(vcross_ds, vdsend, _CMP_GT_OQ));
        const int end_bits  = _mm256_movemask_pd(m_end);
        if (__builtin_expect(end_bits != 0, 0)) {
            vcross_ds = _mm256_blendv_pd(vcross_ds, vdsend, m_end);
            for (int k = 0; k < 4; ++k) {
                if (end_bits & (1 << k)) icr[k] = 0;
            }
        }

        const __m256d vnx = _mm256_fmadd_pd(vcross_ds, vdx, vx);
        const __m256d vny = _mm256_fmadd_pd(vcross_ds, vdy, vy);
        const __m256d vnz = _mm256_fmadd_pd(vcross_ds, vdz, vz);
        vdsend = _mm256_blendv_pd(vdsend, _mm256_sub_pd(vdsend, vcross_ds), m_act);

        /* 5. Integrate RT (mode==0) or tau / tausurf stop (mode==1) for CURRENT cell */
        const __m256d valp = _mm256_set_pd(alp[ic3 - 1], alp[ic2 - 1], alp[ic1 - 1], alp[ic0 - 1]);
        if (mode == 0) {
            const __m256d vsrc = _mm256_set_pd(src[ic3 - 1], src[ic2 - 1], src[ic1 - 1], src[ic0 - 1]);
            vint = cam4_rt1st_avx2(vcross_ds, valp, vsrc, vint, m_act);
        } else if (mode == 2) {
            cam4_rt1st_stokes4_avx2(vcross_ds, valp, m_act, amask, ic0, ic1, ic2, ic3, src, &vst0, &vst1, &vst2, &vst3);
        } else {
            const __m256d vdtau    = _mm256_mul_pd(valp, vcross_ds);
            const __m256d vtau_new = _mm256_add_pd(vint, vdtau);
            const __m256d m_hit    = _mm256_and_pd(m_act, _mm256_cmp_pd(vtau_new, vtstop, _CMP_GE_OQ));
            const int hit_bits     = _mm256_movemask_pd(m_hit);
            if (__builtin_expect(hit_bits != 0, 0)) {
                double px_a[4], py_a[4], pz_a[4], nx_t[4], ny_t[4], nz_t[4], in_a[4], dt_a[4];
                _mm256_storeu_pd(px_a, vx); _mm256_storeu_pd(py_a, vy); _mm256_storeu_pd(pz_a, vz);
                _mm256_storeu_pd(nx_t, vnx); _mm256_storeu_pd(ny_t, vny); _mm256_storeu_pd(nz_t, vnz);
                _mm256_storeu_pd(in_a, vint); _mm256_storeu_pd(dt_a, vdtau);
                for (int k = 0; k < 4; ++k) {
                    if (hit_bits & (1 << k)) {
                        double z_end = nz_t[k];
                        const int tq = tq_arr[k];
                        if (icr[k] != 0) {
                            if (tq) { if (z_end < 0.0) z_end = 0.0; }
                            else    { if (z_end > 0.0) z_end = 0.0; }
                            const int is_eq_t = ((ct2_zero_bits & (1 << k)) != 0) && (icr[k] == (tq ? 4 : 3));
                            if (is_eq_t) z_end = 0.0;
                        }
                        if (taustop[k] <= 0.0) {
                            xstop[k] = -1.0e91; ystop[k] = -1.0e91; zstop[k] = -1.0e91;
                        } else {
                            const double epstau = (taustop[k] - in_a[k]) / dt_a[k];
                            xstop[k] = px_a[k] + epstau * (nx_t[k] - px_a[k]);
                            ystop[k] = py_a[k] + epstau * (ny_t[k] - py_a[k]);
                            zstop[k] = pz_a[k] + epstau * (z_end   - pz_a[k]);
                        }
                        taustop[k]    = 1.0e91;
                        status_out[k] = 7;
                        amask &= ~(1 << k);
                    }
                }
                vtstop = _mm256_loadu_pd(taustop);
            }
            vint = _mm256_blendv_pd(vint, vtau_new, m_act);
            if (amask == 0) {
                _mm256_storeu_pd(rx, vnx); _mm256_storeu_pd(ry, vny); _mm256_storeu_pd(rz, vnz);
                _mm256_storeu_pd(dsend, vdsend);
                _mm256_storeu_pd(intens, vint);
                for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k]; }
                return 0;
            }
        }

        /* 6. Advance cell indices, z-clamp, equator mirror, boundary exits */
        double nx_a[4], ny_a[4], nz_a[4];
        _mm256_storeu_pd(nx_a, vnx);
        _mm256_storeu_pd(ny_a, vny);
        _mm256_storeu_pd(nz_a, vnz);

        int vac_mask = 0;
        int pos_changed = 0;
        int dz_changed  = 0;
        int hole_check_mask = 0;

        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            const int c = icr[k];
            if (c == 0) {
                status_out[k] = 6;
                amask &= ~bit;
                continue;
            }
            const int tq = tq_arr[k];
            if (tq) {
                if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; }
            } else {
                if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; }
            }
            const int is_eq = ((ct2_zero_bits & bit) != 0) && (c == (tq ? 4 : 3));
            if (is_eq) {
                nz_a[k] = 0.0;
                pos_changed = 1;
                if (mirror_eq) {
                    rdz[k] = fabs(rdz[k]);
                    dz_changed = 1;
                }
            }
            if (c == 1) {
                if (ix_a[k] > 1) {
                    ix_a[k] -= 1; ic_a[k] -= 1;
                } else {
                    const double d = 1.0 - margin_small;
                    nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                    pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3;
                    amask &= ~bit;
                    vac_mask |= bit;
                    hole_check_mask |= bit;
                }
            } else if (c == 2) {
                if (ix_a[k] < nx) {
                    ix_a[k] += 1; ic_a[k] += 1;
                } else {
                    const double d = 1.0 + margin_small;
                    nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                    pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 2;
                    amask &= ~bit;
                    hole_check_mask |= bit;
                }
            } else if (c == 3) {
                if (iy_a[k] > 1) {
                    iy_a[k] -= 1; ic_a[k] -= nx;
                } else {
                    const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                    const double d  = margin_small * nz_a[k] / rc;
                    nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d;
                    nz_a[k] += margin_small * rc;
                    pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3;
                    amask &= ~bit;
                    vac_mask |= bit;
                    hole_check_mask |= bit;
                }
            } else { /* c == 4 */
                if (is_eq && mirror_eq) {
                    /* stay in same cell */
                } else if (iy_a[k] < ny) {
                    iy_a[k] += 1; ic_a[k] += nx;
                } else {
                    const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                    const double d  = margin_small * nz_a[k] / rc;
                    nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d;
                    nz_a[k] -= margin_small * rc;
                    pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3;
                    amask &= ~bit;
                    vac_mask |= bit;
                    hole_check_mask |= bit;
                }
            }
        }

        if (pos_changed) {
            vx = _mm256_loadu_pd(nx_a);
            vy = _mm256_loadu_pd(ny_a);
            vz = _mm256_loadu_pd(nz_a);
        } else {
            vx = vnx; vy = vny; vz = vnz;
        }
        if (dz_changed) vdz = _mm256_loadu_pd(rdz);

        /* 7. Update celldxmin + early-abort for new cells & domain exits */
        if (do_celldxmin) {
            if (hole_check_mask != 0) {
                double cdx_a[4];
                _mm256_storeu_pd(cdx_a, vcdx);
                for (int k = 0; k < 4; ++k) {
                    const int bit = 1 << k;
                    if (!(hole_check_mask & bit)) continue;
                    const double dotp = rdx[k]*nx_a[k] + rdy[k]*ny_a[k] + rdz[k]*nz_a[k];
                    const double bx   = nx_a[k] - dotp * rdx[k];
                    const double by   = ny_a[k] - dotp * rdy[k];
                    const double bz   = nz_a[k] - dotp * rdz[k];
                    if (bx*bx + by*by + bz*bz <= rin2) {
                        if (cav_dx < cdx_a[k]) cdx_a[k] = cav_dx;
                        if (refine_thresh > 0.0 && refine_thresh > cdx_a[k] * refine_crit) {
                            status_out[k] = 5;
                            vac_mask &= ~bit;
                        }
                    }
                }
                vcdx = _mm256_loadu_pd(cdx_a);
            }
            if (amask != 0) {
                m_act = mask4_from_bits(amask);
                const int nx0 = (amask & 1) ? ix_a[0] : 1;
                const int nx1 = (amask & 2) ? ix_a[1] : 1;
                const int nx2 = (amask & 4) ? ix_a[2] : 1;
                const int nx3 = (amask & 8) ? ix_a[3] : 1;
                const int ny0 = (amask & 1) ? iy_a[0] : 1;
                const int ny1 = (amask & 2) ? iy_a[1] : 1;
                const int ny2 = (amask & 4) ? iy_a[2] : 1;
                const int ny3 = (amask & 8) ? iy_a[3] : 1;
                const __m256d vdumr = _mm256_set_pd(sph_dumr[nx3-1], sph_dumr[nx2-1], sph_dumr[nx1-1], sph_dumr[nx0-1]);
                const __m256d vrc   = _mm256_set_pd(sph_rc[nx3-1],   sph_rc[nx2-1],   sph_rc[nx1-1],   sph_rc[nx0-1]);
                const __m256d vtht  = _mm256_set_pd(sph_tht[ny3-1],  sph_tht[ny2-1],  sph_tht[ny1-1],  sph_tht[ny0-1]);
                const __m256d vthp  = _mm256_set_pd(sph_thp[ny3-1],  sph_thp[ny2-1],  sph_thp[ny1-1],  sph_thp[ny0-1]);
                const __m256d vdumt = _mm256_mul_pd(vrc, vtht);
                const __m256d vdump = _mm256_mul_pd(vrc, vthp);
                const __m256d vr2   = _mm256_fmadd_pd(vx, vx, _mm256_fmadd_pd(vy, vy, _mm256_mul_pd(vz, vz)));
                const __m256d vr    = _mm256_sqrt_pd(vr2);
                const __m256d vdot  = _mm256_fmadd_pd(vdx, vx, _mm256_fmadd_pd(vdy, vy, _mm256_mul_pd(vdz, vz)));
                const __m256d vproj = _mm256_div_pd(_mm256_and_pd(vdot, vabsm), vr);
                const __m256d vmix  = _mm256_mul_pd(_mm256_fmadd_pd(vaz, vdumt, _mm256_mul_pd(v1maz, vdump)), vproj);
                const __m256d vcand = _mm256_max_pd(vdumr, _mm256_min_pd(_mm256_min_pd(vdumt, vdump), vmix));
                vcdx = _mm256_blendv_pd(vcdx, _mm256_min_pd(vcdx, vcand), m_act);
                if (refine_thresh > 0.0) {
                    const __m256d m_ab = _mm256_and_pd(m_act, _mm256_cmp_pd(vthr, _mm256_mul_pd(vcdx, vcrit), _CMP_GT_OQ));
                    const int ab_bits  = _mm256_movemask_pd(m_ab);
                    if (ab_bits != 0) {
                        for (int k = 0; k < 4; ++k) {
                            if (ab_bits & (1 << k)) {
                                status_out[k] = 5;
                                amask &= ~(1 << k);
                            }
                        }
                    }
                }
            }
        }

        if (vac_mask != 0 || amask == 0) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(dsend, vdsend);
            if (mode == 2) {
                _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
                _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
            } else {
                _mm256_storeu_pd(intens, vint);
            }
            if (do_celldxmin) _mm256_storeu_pd(celldxmin, vcdx);
            for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k]; }
            return vac_mask;
        }
        m_act = mask4_from_bits(amask);
    }

    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(dsend, vdsend);
    if (mode == 2) {
        _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
        _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
    } else {
        _mm256_storeu_pd(intens, vint);
    }
    if (do_celldxmin) _mm256_storeu_pd(celldxmin, vcdx);
    for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k]; }
    return 0;
#else
    (void)nx; (void)ny; (void)mirror_eq; (void)active_mask; (void)mode; (void)do_celldxmin;
    (void)refine_thresh; (void)refine_crit; (void)rin2; (void)cav_dx;
    (void)rsq; (void)th; (void)topq; (void)sph_rc; (void)sph_dumr; (void)sph_tht; (void)sph_thp;
    (void)alp; (void)src; (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)dxy2; (void)dz2; (void)dsend; (void)intens; (void)celldxmin;
    (void)taustop; (void)xstop; (void)ystop; (void)zstop; (void)ix; (void)iy; (void)icell;
    for (int k = 0; k < 4; ++k) if (active_mask & (1 << k)) status_out[k] = 4;
    return active_mask & 15;
#endif
}


int radmc_cam_trace4_cart_reg_avx2(
    int nx, int ny, int nz, int active_mask, int mode,
    const double * __restrict xgrid,
    const double * __restrict ygrid,
    const double * __restrict zgrid,
    const double * __restrict alp,
    const double * __restrict src,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    double * __restrict dsend,
    double * __restrict intens,
    double * __restrict taustop,
    double * __restrict xstop, double * __restrict ystop, double * __restrict zstop,
    int * __restrict ix, int * __restrict iy, int * __restrict iz, int * __restrict icell,
    int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;
#if RADMC_AVX2
    int amask = active_mask & 15;
    if (amask == 0) return 0;

    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d v1e99  = _mm256_set1_pd(1.0e99);
    const int nxy        = nx * ny;

    __m256d m_act  = mask4_from_bits(amask);
    __m256d vx     = _mm256_loadu_pd(rx);
    __m256d vy     = _mm256_loadu_pd(ry);
    __m256d vz     = _mm256_loadu_pd(rz);
    const __m256d vdx    = _mm256_loadu_pd(rdx);
    const __m256d vdy    = _mm256_loadu_pd(rdy);
    const __m256d vdz    = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    __m256d vdsend = _mm256_loadu_pd(dsend);
    __m256d vint   = (mode != 2) ? _mm256_loadu_pd(intens) : vzero;
    __m256d vst0   = (mode == 2) ? _mm256_loadu_pd(intens +  0) : vzero;
    __m256d vst1   = (mode == 2) ? _mm256_loadu_pd(intens +  4) : vzero;
    __m256d vst2   = (mode == 2) ? _mm256_loadu_pd(intens +  8) : vzero;
    __m256d vst3   = (mode == 2) ? _mm256_loadu_pd(intens + 12) : vzero;
    __m256d vtstop = (mode == 1) ? _mm256_loadu_pd(taustop) : _mm256_set1_pd(1.0e91);

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ix_a[4] = { ix[0], ix[1], ix[2], ix[3] };
    int iy_a[4] = { iy[0], iy[1], iy[2], iy[3] };
    int iz_a[4] = { iz[0], iz[1], iz[2], iz[3] };
    int ic_a[4] = { icell[0], icell[1], icell[2], icell[3] };

    for (int step = 0; step < 100000; ++step) {
        const int ix0 = (amask & 1) ? ix_a[0] : 1, ix1 = (amask & 2) ? ix_a[1] : 1;
        const int ix2 = (amask & 4) ? ix_a[2] : 1, ix3 = (amask & 8) ? ix_a[3] : 1;
        const int iy0 = (amask & 1) ? iy_a[0] : 1, iy1 = (amask & 2) ? iy_a[1] : 1;
        const int iy2 = (amask & 4) ? iy_a[2] : 1, iy3 = (amask & 8) ? iy_a[3] : 1;
        const int iz0 = (amask & 1) ? iz_a[0] : 1, iz1 = (amask & 2) ? iz_a[1] : 1;
        const int iz2 = (amask & 4) ? iz_a[2] : 1, iz3 = (amask & 8) ? iz_a[3] : 1;
        const int ic0 = (amask & 1) ? ic_a[0] : 1, ic1 = (amask & 2) ? ic_a[1] : 1;
        const int ic2 = (amask & 4) ? ic_a[2] : 1, ic3 = (amask & 8) ? ic_a[3] : 1;

        const __m256d vx1 = _mm256_set_pd(xgrid[ix3-1], xgrid[ix2-1], xgrid[ix1-1], xgrid[ix0-1]);
        const __m256d vx2 = _mm256_set_pd(xgrid[ix3],   xgrid[ix2],   xgrid[ix1],   xgrid[ix0]);
        const __m256d vy1 = _mm256_set_pd(ygrid[iy3-1], ygrid[iy2-1], ygrid[iy1-1], ygrid[iy0-1]);
        const __m256d vy2 = _mm256_set_pd(ygrid[iy3],   ygrid[iy2],   ygrid[iy1],   ygrid[iy0]);
        const __m256d vz1 = _mm256_set_pd(zgrid[iz3-1], zgrid[iz2-1], zgrid[iz1-1], zgrid[iz0-1]);
        const __m256d vz2 = _mm256_set_pd(zgrid[iz3],   zgrid[iz2],   zgrid[iz1],   zgrid[iz0]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_and_pd(m_act, _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ))));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(dsend, vdsend);
            if (mode == 2) {
                _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
                _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
            } else {
                _mm256_storeu_pd(intens, vint);
            }
            for (int k = 0; k < 4; ++k) {
                ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                if (tie_bits & (1 << k)) status_out[k] = 4;
            }
            return tie_bits;
        }

        const __m256d m_x_lt_y  = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy     = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        __m256d vds             = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x   = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y   = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        const __m256d m_end = _mm256_and_pd(m_act, _mm256_cmp_pd(vds, vdsend, _CMP_GT_OQ));
        const int end_bits  = _mm256_movemask_pd(m_end);
        if (__builtin_expect(end_bits != 0, 0)) {
            vds = _mm256_blendv_pd(vds, vdsend, m_end);
        }

        __m256d vnx = _mm256_blendv_pd(
            _mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
        __m256d vny = _mm256_blendv_pd(
            _mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
        __m256d vnz = _mm256_blendv_pd(
            vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
        if (__builtin_expect(end_bits != 0, 0)) {
            vnx = _mm256_blendv_pd(vnx, _mm256_fmadd_pd(vds, vdx, vx), m_end);
            vny = _mm256_blendv_pd(vny, _mm256_fmadd_pd(vds, vdy, vy), m_end);
            vnz = _mm256_blendv_pd(vnz, _mm256_fmadd_pd(vds, vdz, vz), m_end);
        }
        vdsend = _mm256_blendv_pd(vdsend, _mm256_sub_pd(vdsend, vds), m_act);

        const __m256d valp = _mm256_set_pd(alp[ic3 - 1], alp[ic2 - 1], alp[ic1 - 1], alp[ic0 - 1]);
        if (mode == 0) {
            const __m256d vsrc = _mm256_set_pd(src[ic3 - 1], src[ic2 - 1], src[ic1 - 1], src[ic0 - 1]);
            vint = cam4_rt1st_avx2(vds, valp, vsrc, vint, m_act);
        } else if (mode == 2) {
            cam4_rt1st_stokes4_avx2(vds, valp, m_act, amask, ic0, ic1, ic2, ic3, src, &vst0, &vst1, &vst2, &vst3);
        } else {
            const __m256d vdtau    = _mm256_mul_pd(valp, vds);
            const __m256d vtau_new = _mm256_add_pd(vint, vdtau);
            const __m256d m_hit    = _mm256_and_pd(m_act, _mm256_cmp_pd(vtau_new, vtstop, _CMP_GE_OQ));
            const int hit_bits     = _mm256_movemask_pd(m_hit);
            if (__builtin_expect(hit_bits != 0, 0)) {
                double px_a[4], py_a[4], pz_a[4], nx_t[4], ny_t[4], nz_t[4], in_a[4], dt_a[4];
                _mm256_storeu_pd(px_a, vx); _mm256_storeu_pd(py_a, vy); _mm256_storeu_pd(pz_a, vz);
                _mm256_storeu_pd(nx_t, vnx); _mm256_storeu_pd(ny_t, vny); _mm256_storeu_pd(nz_t, vnz);
                _mm256_storeu_pd(in_a, vint); _mm256_storeu_pd(dt_a, vdtau);
                for (int k = 0; k < 4; ++k) {
                    if (hit_bits & (1 << k)) {
                        if (taustop[k] <= 0.0) {
                            xstop[k] = -1.0e91; ystop[k] = -1.0e91; zstop[k] = -1.0e91;
                        } else {
                            const double epstau = (taustop[k] - in_a[k]) / dt_a[k];
                            xstop[k] = px_a[k] + epstau * (nx_t[k] - px_a[k]);
                            ystop[k] = py_a[k] + epstau * (ny_t[k] - py_a[k]);
                            zstop[k] = pz_a[k] + epstau * (nz_t[k] - pz_a[k]);
                        }
                        taustop[k] = 1.0e91;
                        status_out[k] = 7;
                        amask &= ~(1 << k);
                    }
                }
                vtstop = _mm256_loadu_pd(taustop);
            }
            vint = _mm256_blendv_pd(vint, vtau_new, m_act);
        }

        const int dirx_bits = _mm256_movemask_pd(m_dir_x);
        const int diry_bits = _mm256_movemask_pd(m_dir_y);
        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            if (end_bits & bit) {
                status_out[k] = 6;
                amask &= ~bit;
            } else if (dirx_bits & bit) {
                if (dx_pos_bits & bit) {
                    if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                    else { ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; }
                } else {
                    if (ix_a[k] > 1)  { ix_a[k] -= 1; ic_a[k] -= 1; }
                    else { ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; }
                }
            } else if (diry_bits & bit) {
                if (dy_pos_bits & bit) {
                    if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                    else { ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; }
                } else {
                    if (iy_a[k] > 1)  { iy_a[k] -= 1; ic_a[k] -= nx; }
                    else { ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; }
                }
            } else {
                if (dz_pos_bits & bit) {
                    if (iz_a[k] < nz) { iz_a[k] += 1; ic_a[k] += nxy; }
                    else { ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; }
                } else {
                    if (iz_a[k] > 1)  { iz_a[k] -= 1; ic_a[k] -= nxy; }
                    else { ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; }
                }
            }
        }

        vx = vnx; vy = vny; vz = vnz;
        if (amask == 0) break;
        m_act = mask4_from_bits(amask);
    }

    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(dsend, vdsend);
    if (mode == 2) {
        _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
        _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
    } else {
        _mm256_storeu_pd(intens, vint);
    }
    for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k]; }
    return 0;
#else
    (void)nx; (void)ny; (void)nz; (void)active_mask; (void)mode;
    (void)xgrid; (void)ygrid; (void)zgrid; (void)alp; (void)src;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)invdx; (void)invdy; (void)invdz; (void)dsend; (void)intens;
    (void)taustop; (void)xstop; (void)ystop; (void)zstop;
    (void)ix; (void)iy; (void)iz; (void)icell;
    for (int k = 0; k < 4; ++k) if (active_mask & (1 << k)) status_out[k] = 4;
    return active_mask & 15;
#endif
}


int radmc_cam_trace4_cart_amr_avx2(
    int xdim, int ydim, int zdim, int active_mask, int mode, int do_celldxmin, int abort_level,
    const double * __restrict leaf_bounds,
    const int * __restrict leaf_info,
    const double * __restrict node_xc,
    const int * __restrict node_child,
    const double * __restrict alp,
    const double * __restrict src,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    double * __restrict dsend,
    double * __restrict intens,
    int * __restrict deepest_lvl,
    double * __restrict taustop,
    double * __restrict xstop, double * __restrict ystop, double * __restrict zstop,
    int * __restrict icell,
    int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;
#if RADMC_AVX2
    int amask = active_mask & 15;
    if (amask == 0) return 0;

    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d v1e99  = _mm256_set1_pd(1.0e99);

    __m256d m_act  = mask4_from_bits(amask);
    __m256d vx     = _mm256_loadu_pd(rx);
    __m256d vy     = _mm256_loadu_pd(ry);
    __m256d vz     = _mm256_loadu_pd(rz);
    const __m256d vdx    = _mm256_loadu_pd(rdx);
    const __m256d vdy    = _mm256_loadu_pd(rdy);
    const __m256d vdz    = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    __m256d vdsend = _mm256_loadu_pd(dsend);
    __m256d vint   = (mode != 2) ? _mm256_loadu_pd(intens) : vzero;
    __m256d vst0   = (mode == 2) ? _mm256_loadu_pd(intens +  0) : vzero;
    __m256d vst1   = (mode == 2) ? _mm256_loadu_pd(intens +  4) : vzero;
    __m256d vst2   = (mode == 2) ? _mm256_loadu_pd(intens +  8) : vzero;
    __m256d vst3   = (mode == 2) ? _mm256_loadu_pd(intens + 12) : vzero;
    __m256d vtstop = (mode == 1) ? _mm256_loadu_pd(taustop) : _mm256_set1_pd(1.0e91);

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ic_a[4] = { icell[0], icell[1], icell[2], icell[3] };

    for (int step = 0; step < 100000; ++step) {
        const int ic0 = (amask & 1) ? ic_a[0] : 1, ic1 = (amask & 2) ? ic_a[1] : 1;
        const int ic2 = (amask & 4) ? ic_a[2] : 1, ic3 = (amask & 8) ? ic_a[3] : 1;

        const double *b0 = leaf_bounds + (size_t)(ic0 - 1) * 6;
        const double *b1 = leaf_bounds + (size_t)(ic1 - 1) * 6;
        const double *b2 = leaf_bounds + (size_t)(ic2 - 1) * 6;
        const double *b3 = leaf_bounds + (size_t)(ic3 - 1) * 6;

        const __m256d vx1 = _mm256_set_pd(b3[0], b2[0], b1[0], b0[0]);
        const __m256d vx2 = _mm256_set_pd(b3[1], b2[1], b1[1], b0[1]);
        const __m256d vy1 = _mm256_set_pd(b3[2], b2[2], b1[2], b0[2]);
        const __m256d vy2 = _mm256_set_pd(b3[3], b2[3], b1[3], b0[3]);
        const __m256d vz1 = _mm256_set_pd(b3[4], b2[4], b1[4], b0[4]);
        const __m256d vz2 = _mm256_set_pd(b3[5], b2[5], b1[5], b0[5]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_and_pd(m_act, _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ))));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(dsend, vdsend);
            if (mode == 2) {
                _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
                _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
            } else {
                _mm256_storeu_pd(intens, vint);
            }
            for (int k = 0; k < 4; ++k) {
                icell[k] = ic_a[k];
                if (tie_bits & (1 << k)) status_out[k] = 4;
            }
            return tie_bits;
        }

        const __m256d m_x_lt_y  = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy     = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        __m256d vds             = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x   = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y   = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        const __m256d m_end = _mm256_and_pd(m_act, _mm256_cmp_pd(vds, vdsend, _CMP_GT_OQ));
        const int end_bits  = _mm256_movemask_pd(m_end);
        if (__builtin_expect(end_bits != 0, 0)) {
            vds = _mm256_blendv_pd(vds, vdsend, m_end);
        }

        __m256d vnx = _mm256_blendv_pd(
            _mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
        __m256d vny = _mm256_blendv_pd(
            _mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
        __m256d vnz = _mm256_blendv_pd(
            vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
        if (__builtin_expect(end_bits != 0, 0)) {
            vnx = _mm256_blendv_pd(vnx, _mm256_fmadd_pd(vds, vdx, vx), m_end);
            vny = _mm256_blendv_pd(vny, _mm256_fmadd_pd(vds, vdy, vy), m_end);
            vnz = _mm256_blendv_pd(vnz, _mm256_fmadd_pd(vds, vdz, vz), m_end);
        }
        vdsend = _mm256_blendv_pd(vdsend, _mm256_sub_pd(vdsend, vds), m_act);

        const __m256d valp = _mm256_set_pd(alp[ic3 - 1], alp[ic2 - 1], alp[ic1 - 1], alp[ic0 - 1]);
        if (mode == 0) {
            const __m256d vsrc = _mm256_set_pd(src[ic3 - 1], src[ic2 - 1], src[ic1 - 1], src[ic0 - 1]);
            vint = cam4_rt1st_avx2(vds, valp, vsrc, vint, m_act);
        } else if (mode == 2) {
            cam4_rt1st_stokes4_avx2(vds, valp, m_act, amask, ic0, ic1, ic2, ic3, src, &vst0, &vst1, &vst2, &vst3);
        } else {
            const __m256d vdtau    = _mm256_mul_pd(valp, vds);
            const __m256d vtau_new = _mm256_add_pd(vint, vdtau);
            const __m256d m_hit    = _mm256_and_pd(m_act, _mm256_cmp_pd(vtau_new, vtstop, _CMP_GE_OQ));
            const int hit_bits     = _mm256_movemask_pd(m_hit);
            if (__builtin_expect(hit_bits != 0, 0)) {
                double px_a[4], py_a[4], pz_a[4], nx_t[4], ny_t[4], nz_t[4], in_a[4], dt_a[4];
                _mm256_storeu_pd(px_a, vx); _mm256_storeu_pd(py_a, vy); _mm256_storeu_pd(pz_a, vz);
                _mm256_storeu_pd(nx_t, vnx); _mm256_storeu_pd(ny_t, vny); _mm256_storeu_pd(nz_t, vnz);
                _mm256_storeu_pd(in_a, vint); _mm256_storeu_pd(dt_a, vdtau);
                for (int k = 0; k < 4; ++k) {
                    if (hit_bits & (1 << k)) {
                        if (taustop[k] <= 0.0) {
                            xstop[k] = -1.0e91; ystop[k] = -1.0e91; zstop[k] = -1.0e91;
                        } else {
                            const double epstau = (taustop[k] - in_a[k]) / dt_a[k];
                            xstop[k] = px_a[k] + epstau * (nx_t[k] - px_a[k]);
                            ystop[k] = py_a[k] + epstau * (ny_t[k] - py_a[k]);
                            zstop[k] = pz_a[k] + epstau * (nz_t[k] - pz_a[k]);
                        }
                        taustop[k] = 1.0e91;
                        status_out[k] = 7;
                        amask &= ~(1 << k);
                    }
                }
                vtstop = _mm256_loadu_pd(taustop);
            }
            vint = _mm256_blendv_pd(vint, vtau_new, m_act);
        }

        const int dirx_bits = _mm256_movemask_pd(m_dir_x);
        const int diry_bits = _mm256_movemask_pd(m_dir_y);
        int unpacked = 0, pos_nudged = 0;
        double nx_a[4], ny_a[4], nz_a[4];

        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            if (end_bits & bit) {
                status_out[k] = 6;
                amask &= ~bit;
                continue;
            }
            const int *info = leaf_info + (size_t)(ic_a[k] - 1) * 10;
            int idir, ilr, nxt;
            if (dirx_bits & bit) {
                idir = 1;
                if (dx_pos_bits & bit) { ilr = 1; nxt = info[5]; }
                else                   { ilr = 2; nxt = info[4]; }
            } else if (diry_bits & bit) {
                idir = 2;
                if (dy_pos_bits & bit) { ilr = 1; nxt = info[7]; }
                else                   { ilr = 2; nxt = info[6]; }
            } else {
                idir = 3;
                if (dz_pos_bits & bit) { ilr = 1; nxt = info[9]; }
                else                   { ilr = 2; nxt = info[8]; }
            }
            if (nxt > 0) {
                ic_a[k] = nxt;
            } else if (nxt == 0) {
                ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; continue;
            } else {
                if (!unpacked) {
                    _mm256_storeu_pd(nx_a, vnx);
                    _mm256_storeu_pd(ny_a, vny);
                    _mm256_storeu_pd(nz_a, vnz);
                    unpacked = 1;
                }
                double xk = nx_a[k], yk = ny_a[k], zk = nz_a[k];
                ic_a[k] = amr_descend_flat(-nxt, idir, ilr, xdim, ydim, zdim, node_xc, node_child, &xk, &yk, &zk);
                if (xk != nx_a[k] || yk != ny_a[k] || zk != nz_a[k]) {
                    nx_a[k] = xk; ny_a[k] = yk; nz_a[k] = zk; pos_nudged = 1;
                }
            }
            if (do_celldxmin) {
                const int lvl = leaf_info[(size_t)(ic_a[k] - 1) * 10 + 3];
                if (lvl > deepest_lvl[k]) deepest_lvl[k] = lvl;
                if (abort_level >= 0 && lvl >= abort_level) {
                    status_out[k] = 5;
                    amask &= ~bit;
                }
            }
        }

        if (pos_nudged) {
            vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a);
        } else {
            vx = vnx; vy = vny; vz = vnz;
        }
        if (amask == 0) break;
        m_act = mask4_from_bits(amask);
    }

    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(dsend, vdsend);
    if (mode == 2) {
        _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
        _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
    } else {
        _mm256_storeu_pd(intens, vint);
    }
    for (int k = 0; k < 4; ++k) icell[k] = ic_a[k];
    return 0;
#else
    (void)xdim; (void)ydim; (void)zdim; (void)active_mask; (void)mode; (void)do_celldxmin; (void)abort_level;
    (void)leaf_bounds; (void)leaf_info; (void)node_xc; (void)node_child; (void)alp; (void)src;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)invdx; (void)invdy; (void)invdz; (void)dsend; (void)intens; (void)deepest_lvl;
    (void)taustop; (void)xstop; (void)ystop; (void)zstop; (void)icell;
    for (int k = 0; k < 4; ++k) if (active_mask & (1 << k)) status_out[k] = 4;
    return active_mask & 15;
#endif
}



/* ============================================================================
 * Fast lock-free IEEE-754 scientific ASCII formatters (zero log10, zero 64-bit
 * digit divisions) for camera_write_image and camera_write_tausurface_3d.
 * ============================================================================ */

static const char radmc_dig2[200] =
    "0001020304050607080910111213141516171819"
    "2021222324252627282930313233343536373839"
    "4041424344454647484950515253545556575859"
    "6061626364656667686970717273747576777879"
    "8081828384858687888990919293949596979899";

static const long double radmc_pow10_pos[] = {
    1e0L,   1e1L,   1e2L,   1e3L,   1e4L,   1e5L,   1e6L,   1e7L,   1e8L,   1e9L,
    1e10L,  1e11L,  1e12L,  1e13L,  1e14L,  1e15L,  1e16L,  1e17L,  1e18L,  1e19L,
    1e20L,  1e21L,  1e22L,  1e23L,  1e24L,  1e25L,  1e26L,  1e27L,  1e28L,  1e29L,
    1e30L,  1e31L,  1e32L,  1e33L,  1e34L,  1e35L,  1e36L,  1e37L,  1e38L,  1e39L,
    1e40L,  1e41L,  1e42L,  1e43L,  1e44L,  1e45L,  1e46L,  1e47L,  1e48L,  1e49L,
    1e50L,  1e51L,  1e52L,  1e53L,  1e54L,  1e55L,  1e56L,  1e57L,  1e58L,  1e59L,
    1e60L,  1e61L,  1e62L,  1e63L,  1e64L,  1e65L,  1e66L,  1e67L,  1e68L,  1e69L,
    1e70L,  1e71L,  1e72L,  1e73L,  1e74L,  1e75L,  1e76L,  1e77L,  1e78L,  1e79L,
    1e80L,  1e81L,  1e82L,  1e83L,  1e84L,  1e85L,  1e86L,  1e87L,  1e88L,  1e89L,
    1e90L,  1e91L,  1e92L,  1e93L,  1e94L,  1e95L,  1e96L,  1e97L,  1e98L,  1e99L,
    1e100L, 1e101L, 1e102L, 1e103L, 1e104L, 1e105L, 1e106L, 1e107L, 1e108L, 1e109L,
    1e110L, 1e111L, 1e112L, 1e113L, 1e114L
};

/* For 1e-98 <= av <= 1e98, scale once to 6 or 14 significant digits.
 * Near a rounding midpoint, let libc round the original value to avoid
 * double rounding and to preserve ties-to-even. */
static inline uint64_t radmc_decimal_digits(double av, int digits, int *e)
{
    uint64_t bits;
    memcpy(&bits, &av, sizeof(bits));
    const int exp2 = (int)(bits >> 52) - 1023;
    *e = (((exp2 + 1024) * 78913) >> 18) - 307;
    const int shift = digits - *e;
    const long double limit = radmc_pow10_pos[digits];
    long double m = shift >= 0 ? av * radmc_pow10_pos[shift] : av / radmc_pow10_pos[-shift];
    if (m >= limit) { m *= 0.1L; ++*e; }
    else if (m < limit * 0.1L) { m *= 10.0L; --*e; }

    const int64_t q = (int64_t)(m + 0.5L);
    if (__builtin_expect(fabsl(m - q) >= 0.5L - 2.5L * LDBL_EPSILON * m, 0)) {
        char tmp[32];
        snprintf(tmp, sizeof(tmp), "%.*E", digits - 1, av);
        *e = atoi(tmp + digits + 2) + 1;
        tmp[1] = tmp[0];  /* drop the decimal point */
        return strtoull(tmp + 1, NULL, 10);
    }
    return (uint64_t)q;
}

static inline void radmc_fmt_e21_14_one(double val, char * __restrict s)
{
    if (val == 0.0) {
        memcpy(s, " 0.00000000000000E+00", 21);
        return;
    }
    double av;
    if (val < 0.0) { s[0] = '-'; av = -val; }
    else           { s[0] = ' '; av =  val; }

    if (__builtin_expect(!(av >= 1.0e-98 && av <= 1.0e98), 0)) {
        char tmp[32];
        int len = snprintf(tmp, sizeof(tmp), "%21.13E", val);
        if (len == 21) {
            memcpy(s, tmp, 21);
        } else if (len > 21) {
            memcpy(s, tmp, 21);
        } else {
            int pad = 21 - len;
            for (int j = 0; j < pad; ++j) s[j] = ' ';
            memcpy(s + pad, tmp, (size_t)len);
        }
        return;
    }

    int e;
    uint64_t q = radmc_decimal_digits(av, 14, &e);
    if (__builtin_expect(q >= 100000000000000ULL, 0)) {
        q = 10000000000000ULL;
        e += 1;
    }
    if (__builtin_expect(e < -99 || e > 99, 0)) {
        char tmp[32];
        int len = snprintf(tmp, sizeof(tmp), "%21.13E", val);
        int ncp = (len < 21) ? len : 21;
        int pad = 21 - ncp;
        for (int j = 0; j < pad; ++j) s[j] = ' ';
        memcpy(s + pad, tmp, (size_t)ncp);
        return;
    }

    /* Split 14-digit q into 6-digit hi + 8-digit lo for fast 32-bit digit pairs */
    const uint32_t hi = (uint32_t)(q / 100000000ULL);
    const uint32_t lo = (uint32_t)(q - (uint64_t)hi * 100000000ULL);

    const uint32_t p0 = hi / 10000U;
    const uint32_t hr = hi - p0 * 10000U;
    const uint32_t p1 = hr / 100U;
    const uint32_t p2 = hr - p1 * 100U;

    const uint32_t lo_hi = lo / 10000U;
    const uint32_t lo_lo = lo - lo_hi * 10000U;
    const uint32_t p3 = lo_hi / 100U;
    const uint32_t p4 = lo_hi - p3 * 100U;
    const uint32_t p5 = lo_lo / 100U;
    const uint32_t p6 = lo_lo - p5 * 100U;

    s[1] = '0'; s[2] = '.';
    memcpy(s +  3, radmc_dig2 + 2U * p0, 2);
    memcpy(s +  5, radmc_dig2 + 2U * p1, 2);
    memcpy(s +  7, radmc_dig2 + 2U * p2, 2);
    memcpy(s +  9, radmc_dig2 + 2U * p3, 2);
    memcpy(s + 11, radmc_dig2 + 2U * p4, 2);
    memcpy(s + 13, radmc_dig2 + 2U * p5, 2);
    memcpy(s + 15, radmc_dig2 + 2U * p6, 2);
    s[17] = 'E';
    int ae;
    if (e >= 0) { s[18] = '+'; ae =  e; }
    else        { s[18] = '-'; ae = -e; }
    memcpy(s + 19, radmc_dig2 + 2 * ae, 2);
}

static inline void radmc_fmt_e13_6_one(double val, char * __restrict s)
{
    if (val == 0.0) {
        memcpy(s, " 0.000000E+00", 13);
        return;
    }
    double av;
    if (val < 0.0) { s[0] = '-'; av = -val; }
    else           { s[0] = ' '; av =  val; }

    if (__builtin_expect(!(av >= 1.0e-98 && av <= 1.0e98), 0)) {
        char tmp[32];
        int len = snprintf(tmp, sizeof(tmp), "%13.5E", val);
        int ncp = (len < 13) ? len : 13;
        int pad = 13 - ncp;
        for (int j = 0; j < pad; ++j) s[j] = ' ';
        memcpy(s + pad, tmp, (size_t)ncp);
        return;
    }

    int e;
    uint32_t q = (uint32_t)radmc_decimal_digits(av, 6, &e);
    if (__builtin_expect(q >= 1000000U, 0)) {
        q = 100000U;
        e += 1;
    }
    if (__builtin_expect(e < -99 || e > 99, 0)) {
        char tmp[32];
        int len = snprintf(tmp, sizeof(tmp), "%13.5E", val);
        int ncp = (len < 13) ? len : 13;
        int pad = 13 - ncp;
        for (int j = 0; j < pad; ++j) s[j] = ' ';
        memcpy(s + pad, tmp, (size_t)ncp);
        return;
    }

    const uint32_t p0 = q / 10000U;
    const uint32_t qr = q - p0 * 10000U;
    const uint32_t p1 = qr / 100U;
    const uint32_t p2 = qr - p1 * 100U;

    s[1] = '0'; s[2] = '.';
    memcpy(s + 3, radmc_dig2 + 2U * p0, 2);
    memcpy(s + 5, radmc_dig2 + 2U * p1, 2);
    memcpy(s + 7, radmc_dig2 + 2U * p2, 2);
    s[9] = 'E';
    int ae;
    if (e >= 0) { s[10] = '+'; ae =  e; }
    else        { s[10] = '-'; ae = -e; }
    memcpy(s + 11, radmc_dig2 + 2 * ae, 2);
}

void radmc_fmt_e21_14_row(int nx, int donoclip, const double * __restrict vals, char * __restrict out)
{
    for (int ix = 0; ix < nx; ++ix) {
        char *dst = out + (size_t)ix * 22;
        const double v = vals[ix];
        if (donoclip || v > 1.0e-97) {
            radmc_fmt_e21_14_one(v, dst);
            dst[21] = '\n';
        } else {
            memcpy(dst, " 0.00000000000000E+00\n", 22);
        }
    }
}

void radmc_fmt_e21_14_stokes_row(
    int nx, int donoclip,
    const double * __restrict vI, const double * __restrict vQ,
    const double * __restrict vU, const double * __restrict vV,
    char * __restrict out)
{
    for (int ix = 0; ix < nx; ++ix) {
        char *dst = out + (size_t)ix * 89;
        const double st[4] = { vI[ix], vQ[ix], vU[ix], vV[ix] };
        for (int k = 0; k < 4; ++k) {
            char *f = dst + k * 22;
            const double v = st[k];
            if (!donoclip && fabs(v) <= 1.0e-97) {
                memcpy(f, " 0.00000000000000E+00 ", 22);
            } else {
                radmc_fmt_e21_14_one(v, f);
                f[21] = ' ';
            }
        }
        dst[88] = '\n';
    }
}

void radmc_fmt_e13_6_t3d_row(
    int nx,
    const double * __restrict vx,
    const double * __restrict vy,
    const double * __restrict vz,
    char * __restrict out)
{
    for (int ix = 0; ix < nx; ++ix) {
        char *dst = out + (size_t)ix * 43;
        radmc_fmt_e13_6_one(vx[ix], dst);
        dst[13] = ' ';
        radmc_fmt_e13_6_one(vy[ix], dst + 14);
        dst[27] = ' ';
        radmc_fmt_e13_6_one(vz[ix], dst + 28);
        dst[41] = ' ';
        dst[42] = '\n';
    }
}

/* ============================================================================
 * Hybrid-core P-core-first Linux CPU affinity (safe, non-intrusive).
 * Restricts unpinned runs (when nthreads < n_online_cpus and user has not set
 * taskset/OMP_PROC_BIND/OMP_PLACES/GOMP_CPU_AFFINITY) to the fastest frequency
 * tier(s) needed for nthreads, preventing 1-4T runs from landing on E/LPE cores
 * and 5-12T runs from spilling across tiles onto LPE cores.
 * ============================================================================ */
void radmc_pin_pcores_if_auto(int nthreads)
{
#ifdef __linux__
    if (nthreads <= 0) return;
    if (getenv("OMP_PROC_BIND") != NULL ||
        getenv("OMP_PLACES") != NULL ||
        getenv("GOMP_CPU_AFFINITY") != NULL) {
        return;
    }

    cpu_set_t orig_set;
    CPU_ZERO(&orig_set);
    if (sched_getaffinity(0, sizeof(orig_set), &orig_set) != 0) return;

    const long n_online = sysconf(_SC_NPROCESSORS_ONLN);
    const int n_avail   = CPU_COUNT(&orig_set);
    if (n_online <= 1 || n_avail <= 1) return;
    /* Never override explicit user/scheduler taskset or cgroup CPU pinning */
    if (n_avail < (int)n_online) return;
    if (nthreads >= n_avail) return;

    int cpus[1024];
    long freqs[1024];
    int n_found = 0;
    long f_min = 0, f_max = 0;

    for (int c = 0; c < CPU_SETSIZE && c < 1024; ++c) {
        if (!CPU_ISSET(c, &orig_set)) continue;
        char path[128];
        snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%d/cpufreq/cpuinfo_max_freq", c);
        FILE *fp = fopen(path, "r");
        if (!fp) return; /* Not a cpufreq Linux host (e.g., VM/container): leave untouched */
        long f = 0;
        const int ok = (fscanf(fp, "%ld", &f) == 1 && f > 0);
        fclose(fp);
        if (!ok) return;
        cpus[n_found]  = c;
        freqs[n_found] = f;
        if (n_found == 0 || f < f_min) f_min = f;
        if (n_found == 0 || f > f_max) f_max = f;
        ++n_found;
    }

    if (n_found != n_avail || f_max <= f_min) return; /* Homogeneous CPU: no-op */

    /* Sort descending by max_freq, tie-breaking by ascending cpu_id */
    for (int i = 1; i < n_found; ++i) {
        const int ci  = cpus[i];
        const long fi = freqs[i];
        int j = i - 1;
        while (j >= 0 && (freqs[j] < fi || (freqs[j] == fi && cpus[j] > ci))) {
            cpus[j + 1]  = cpus[j];
            freqs[j + 1] = freqs[j];
            --j;
        }
        cpus[j + 1]  = ci;
        freqs[j + 1] = fi;
    }

    /* Include all CPUs in the top frequency tier(s) required for nthreads (within 150 MHz) */
    const long cut_freq = freqs[nthreads - 1] - 150000L;
    cpu_set_t new_set;
    CPU_ZERO(&new_set);
    int n_sel = 0;
    for (int i = 0; i < n_found; ++i) {
        if (freqs[i] >= cut_freq) {
            CPU_SET(cpus[i], &new_set);
            ++n_sel;
        }
    }
    if (n_sel >= nthreads && n_sel < n_avail) {
        (void)sched_setaffinity(0, sizeof(new_set), &new_set);
    }
#else
    (void)nthreads;
#endif
}


/* ============================================================================
 * 4-photon AVX2 thermal Monte Carlo walker for 3D regular spherical grids
 * (extends radmc_mc_walk4_spher2d_avx2 with vectorized phi-plane crossings
 *  and cyclic phi wraparound).
 * ============================================================================ */
int radmc_mc_walk4_spher3d_avx2(
    int nx, int ny, int nz, int nspec, int mirror_eq, int cyclic_phi, int single_thr,
    const double * __restrict rsq,
    const double * __restrict th,
    const double * __restrict ph,
    const int * __restrict topq,
    const double * __restrict dustdens,
    double * __restrict cumen,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    const double * __restrict ener,
    double * __restrict tau, const double * __restrict taupath,
    const double * __restrict ka1, const double * __restrict ks1,
    const double * __restrict ka2, const double * __restrict ks2,
    int * __restrict icell, int * __restrict ix, int * __restrict iy, int * __restrict iz,
    double * __restrict prev_x, double * __restrict prev_y, double * __restrict prev_z,
    double * __restrict prev_dz,
    double * __restrict ds_out, double * __restrict dtau_out,
    double * __restrict aa1_out, double * __restrict aa2_out,
    double * __restrict as1_out, double * __restrict as2_out,
    int * __restrict icell_next_out, int * __restrict status_out)
{
    const double margin_small = 5.0e-12;
    const double small_val    = 1.0e-12;
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vone   = _mm256_set1_pd(1.0);
    const __m256d vtwo   = _mm256_set1_pd(2.0);
    const __m256d v1e50  = _mm256_set1_pd(1.0e50);
    const __m256d vsmall = _mm256_set1_pd(small_val);
    const __m256d vnsm   = _mm256_set1_pd(-small_val);
    const int nxy        = nx * ny;

    __m256d vx       = _mm256_loadu_pd(rx);
    __m256d vy       = _mm256_loadu_pd(ry);
    __m256d vz       = _mm256_loadu_pd(rz);
    const __m256d vdx   = _mm256_loadu_pd(rdx);
    const __m256d vdy   = _mm256_loadu_pd(rdy);
    __m256d vdz         = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    const __m256d vener = _mm256_loadu_pd(ener);
    __m256d vtau        = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);
    const __m256d vka1 = _mm256_loadu_pd(ka1);
    const __m256d vks1 = _mm256_loadu_pd(ks1);
    const __m256d vka2 = (nspec == 2) ? _mm256_loadu_pd(ka2) : vzero;
    const __m256d vks2 = (nspec == 2) ? _mm256_loadu_pd(ks2) : vzero;

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];
    int ix0 = ix[0], ix1 = ix[1], ix2 = ix[2], ix3 = ix[3];
    int iy0 = iy[0], iy1 = iy[1], iy2 = iy[2], iy3 = iy[3];
    int iz0 = iz[0], iz1 = iz[1], iz2 = iz[2], iz3 = iz[3];

    for (int step = 0; step < 100000; ++step) {
        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        /* Radial spheres */
        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4] = {
            (hit_in_bits & 1) ? 1 : 2,
            (hit_in_bits & 2) ? 1 : 2,
            (hit_in_bits & 4) ? 1 : 2,
            (hit_in_bits & 8) ? 1 : 2
        };

        /* Theta cones */
        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);
        const int tq_arr[4] = { topq[iy0 - 1], topq[iy1 - 1], topq[iy2 - 1], topq[iy3 - 1] };

        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits  = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq   = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
            }
        }
        {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));
            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                }
            }
        }
        if (ct2_zero_bits != 15) {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));
            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                }
            }
        }

        /* Phi planes (4x4 AVX2 transpose) */
        {
            const __m256d pr0 = _mm256_loadu_pd(ph + (size_t)(iz0 - 1) * 4);
            const __m256d pr1 = _mm256_loadu_pd(ph + (size_t)(iz1 - 1) * 4);
            const __m256d pr2 = _mm256_loadu_pd(ph + (size_t)(iz2 - 1) * 4);
            const __m256d pr3 = _mm256_loadu_pd(ph + (size_t)(iz3 - 1) * 4);
            const __m256d pt0 = _mm256_unpacklo_pd(pr0, pr1);
            const __m256d pt1 = _mm256_unpackhi_pd(pr0, pr1);
            const __m256d pt2 = _mm256_unpacklo_pd(pr2, pr3);
            const __m256d pt3 = _mm256_unpackhi_pd(pr2, pr3);
            const __m256d vsp1 = _mm256_permute2f128_pd(pt0, pt2, 0x20);
            const __m256d vcp1 = _mm256_permute2f128_pd(pt1, pt3, 0x20);
            const __m256d vsp2 = _mm256_permute2f128_pd(pt0, pt2, 0x31);
            const __m256d vcp2 = _mm256_permute2f128_pd(pt1, pt3, 0x31);
            const __m256d m_big = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);

            /* Phi wall 1 */
            const __m256d vd2_1 = _mm256_fmsub_pd(vdy, vcp1, _mm256_mul_pd(vdx, vsp1));
            const __m256d vd1_1 = _mm256_fmsub_pd(vx, vsp1, _mm256_mul_pd(vy, vcp1));
            const __m256d m_p1  = _mm256_and_pd(
                _mm256_and_pd(_mm256_cmp_pd(vd2_1, vnsm, _CMP_LT_OQ), _mm256_cmp_pd(vd1_1, vzero, _CMP_LE_OQ)),
                _mm256_or_pd(m_big, _mm256_cmp_pd(vd1_1, _mm256_mul_pd(vcross_ds, vd2_1), _CMP_GT_OQ)));
            if (_mm256_movemask_pd(m_p1)) {
                const __m256d vdsp1 = _mm256_div_pd(vd1_1, _mm256_blendv_pd(vone, vd2_1, m_p1));
                const __m256d m_w1  = _mm256_and_pd(m_p1, _mm256_cmp_pd(vdsp1, vcross_ds, _CMP_LT_OQ));
                const int w1 = _mm256_movemask_pd(m_w1);
                if (w1) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vdsp1, m_w1);
                    for (int k = 0; k < 4; ++k) if (w1 & (1 << k)) icr[k] = 5;
                }
            }

            /* Phi wall 2 */
            const __m256d vd2_2 = _mm256_fmsub_pd(vdy, vcp2, _mm256_mul_pd(vdx, vsp2));
            const __m256d vd1_2 = _mm256_fmsub_pd(vx, vsp2, _mm256_mul_pd(vy, vcp2));
            const __m256d m_p2  = _mm256_and_pd(
                _mm256_and_pd(_mm256_cmp_pd(vd2_2, vsmall, _CMP_GT_OQ), _mm256_cmp_pd(vd1_2, vzero, _CMP_GE_OQ)),
                _mm256_or_pd(_mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ),
                             _mm256_cmp_pd(vd1_2, _mm256_mul_pd(vcross_ds, vd2_2), _CMP_LT_OQ)));
            if (_mm256_movemask_pd(m_p2)) {
                const __m256d vdsp2 = _mm256_div_pd(vd1_2, _mm256_blendv_pd(vone, vd2_2, m_p2));
                const __m256d m_w2  = _mm256_and_pd(m_p2, _mm256_cmp_pd(vdsp2, vcross_ds, _CMP_LT_OQ));
                const int w2 = _mm256_movemask_pd(m_w2);
                if (w2) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vdsp2, m_w2);
                    for (int k = 0; k < 4; ++k) if (w2 & (1 << k)) icr[k] = 6;
                }
            }
        }

        /* Opacity & dtau */
        __m256d vaa1, vaa2, vas1, vas2, valpha;
        if (nspec == 1) {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[ic3 - 1], dustdens[ic2 - 1], dustdens[ic1 - 1], dustdens[ic0 - 1]);
            vaa1 = _mm256_mul_pd(vrho1, vka1); vas1 = _mm256_mul_pd(vrho1, vks1);
            vaa2 = vzero; vas2 = vzero;
            valpha = _mm256_add_pd(vaa1, vas1);
        } else {
            const __m256d vrho1 = _mm256_set_pd(
                dustdens[2*(ic3-1)], dustdens[2*(ic2-1)], dustdens[2*(ic1-1)], dustdens[2*(ic0-1)]);
            const __m256d vrho2 = _mm256_set_pd(
                dustdens[2*(ic3-1)+1], dustdens[2*(ic2-1)+1], dustdens[2*(ic1-1)+1], dustdens[2*(ic0-1)+1]);
            vaa1 = _mm256_mul_pd(vrho1, vka1); vaa2 = _mm256_mul_pd(vrho2, vka2);
            vas1 = _mm256_mul_pd(vrho1, vks1); vas2 = _mm256_mul_pd(vrho2, vks2);
            valpha = _mm256_add_pd(_mm256_add_pd(vaa1, vaa2), _mm256_add_pd(vas1, vas2));
        }

        const __m256d vdtau     = _mm256_mul_pd(valpha, vcross_ds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const int ev_mask       = _mm256_movemask_pd(_mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ));

        const __m256d vnx   = _mm256_fmadd_pd(vcross_ds, vdx, vx);
        const __m256d vny   = _mm256_fmadd_pd(vcross_ds, vdy, vy);
        const __m256d vnz   = _mm256_fmadd_pd(vcross_ds, vdz, vz);
        const __m256d vdum  = _mm256_mul_pd(vcross_ds, vener);
        const __m256d vdep1 = _mm256_mul_pd(vdum, vaa1);
        const __m256d vdep2 = (nspec == 2) ? _mm256_mul_pd(vdum, vaa2) : vzero;

        double dep1_a[4], dep2_a[4];
        _mm256_storeu_pd(dep1_a, vdep1);
        if (nspec == 2) _mm256_storeu_pd(dep2_a, vdep2);
        else { dep2_a[0] = 0.0; dep2_a[1] = 0.0; dep2_a[2] = 0.0; dep2_a[3] = 0.0; }

        if (ev_mask == 0) {
            mc_deposit_cumen(cumen, ic0, nspec, single_thr, dep1_a[0], dep2_a[0]);
            mc_deposit_cumen(cumen, ic1, nspec, single_thr, dep1_a[1], dep2_a[1]);
            mc_deposit_cumen(cumen, ic2, nspec, single_thr, dep1_a[2], dep2_a[2]);
            mc_deposit_cumen(cumen, ic3, nspec, single_thr, dep1_a[3], dep2_a[3]);

            vtau = vtau_next;
            double nx_a[4], ny_a[4], nz_a[4];
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = 0, dz_changed = 0, pos_changed = 0;

            for (int k = 0; k < 4; ++k) {
                const int tq = tq_arr[k];
                if (tq) { if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
                else    { if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
                const int is_eq = ((ct2_zero_bits & (1 << k)) != 0) && (icr[k] == (tq ? 4 : 3));
                if (is_eq) {
                    nz_a[k] = 0.0; pos_changed = 1;
                    if (mirror_eq) { rdz[k] = fabs(rdz[k]); dz_changed = 1; }
                }
                const int c = icr[k];
                if (c == 1) {
                    if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                    else {
                        const double d = 1.0 - margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                } else if (c == 2) {
                    if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                    else {
                        const double d = 1.0 + margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 2; stop_mask |= (1 << k);
                    }
                } else if (c == 3) {
                    if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                    else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                } else if (c == 4) {
                    if (is_eq && mirror_eq) {
                        /* stay */
                    } else if (iy_a[k] < ny) {
                        iy_a[k] += 1; ic_a[k] += nx;
                    } else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                } else if (c == 5) {
                    if (iz_a[k] > 1) { iz_a[k] -= 1; ic_a[k] -= nxy; }
                    else if (cyclic_phi) { iz_a[k] = nz; ic_a[k] += (nz - 1) * nxy; }
                    else {
                        const double ox = nx_a[k], oy = ny_a[k];
                        nx_a[k] = ox + margin_small * oy; ny_a[k] = oy - margin_small * ox;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                } else { /* c == 6 */
                    if (iz_a[k] < nz) { iz_a[k] += 1; ic_a[k] += nxy; }
                    else if (cyclic_phi) { iz_a[k] = 1; ic_a[k] -= (nz - 1) * nxy; }
                    else {
                        const double ox = nx_a[k], oy = ny_a[k];
                        nx_a[k] = ox - margin_small * oy; ny_a[k] = oy + margin_small * ox;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= (1 << k);
                    }
                }
            }

            if (stop_mask != 0) {
                for (int k = 0; k < 4; ++k) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
                _mm256_storeu_pd(tau, vtau);
                return stop_mask;
            }
            if (pos_changed) {
                vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a);
            } else {
                vx = vnx; vy = vny; vz = vnz;
            }
            if (dz_changed) vdz = _mm256_loadu_pd(rdz);
            ix0 = ix_a[0]; ix1 = ix_a[1]; ix2 = ix_a[2]; ix3 = ix_a[3];
            iy0 = iy_a[0]; iy1 = iy_a[1]; iy2 = iy_a[2]; iy3 = iy_a[3];
            iz0 = iz_a[0]; iz1 = iz_a[1]; iz2 = iz_a[2]; iz3 = iz_a[3];
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            double px_a[4], py_a[4], pz_a[4], pdz_a[4], nx_a[4], ny_a[4], nz_a[4];
            double ds_a[4], dt_a[4], tau_old[4], tau_new[4];
            _mm256_storeu_pd(px_a, vx); _mm256_storeu_pd(py_a, vy); _mm256_storeu_pd(pz_a, vz);
            _mm256_storeu_pd(pdz_a, vdz);
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            _mm256_storeu_pd(ds_a, vcross_ds); _mm256_storeu_pd(dt_a, vdtau);
            _mm256_storeu_pd(tau_old, vtau); _mm256_storeu_pd(tau_new, vtau_next);
            _mm256_storeu_pd(aa1_out, vaa1); _mm256_storeu_pd(as1_out, vas1);
            if (nspec == 2) { _mm256_storeu_pd(aa2_out, vaa2); _mm256_storeu_pd(as2_out, vas2); }
            else { for (int k = 0; k < 4; ++k) { aa2_out[k] = 0.0; as2_out[k] = 0.0; } }

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = ev_mask;

            for (int k = 0; k < 4; ++k) {
                if (ev_mask & (1 << k)) {
                    prev_x[k] = px_a[k]; prev_y[k] = py_a[k]; prev_z[k] = pz_a[k];
                    prev_dz[k] = pdz_a[k];
                    ds_out[k] = ds_a[k]; dtau_out[k] = dt_a[k];
                    tau[k] = tau_old[k];
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                    icell_next_out[k] = ic_a[k];
                    status_out[k] = 1;
                } else {
                    mc_deposit_cumen(cumen, ic_a[k], nspec, single_thr, dep1_a[k], dep2_a[k]);
                    tau[k] = tau_new[k];
                    const int tq = tq_arr[k];
                    if (tq) { if (nz_a[k] < 0.0) nz_a[k] = 0.0; }
                    else    { if (nz_a[k] > 0.0) nz_a[k] = 0.0; }
                    const int is_eq = ((ct2_zero_bits & (1 << k)) != 0) && (icr[k] == (tq ? 4 : 3));
                    if (is_eq) {
                        nz_a[k] = 0.0;
                        if (mirror_eq) rdz[k] = fabs(rdz[k]);
                    }
                    const int c = icr[k];
                    if (c == 1) {
                        if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                        else {
                            const double d = 1.0 - margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    } else if (c == 2) {
                        if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                        else {
                            const double d = 1.0 + margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 2; stop_mask |= (1 << k);
                        }
                    } else if (c == 3) {
                        if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    } else if (c == 4) {
                        if (is_eq && mirror_eq) { /* stay */ }
                        else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    } else if (c == 5) {
                        if (iz_a[k] > 1) { iz_a[k] -= 1; ic_a[k] -= nxy; }
                        else if (cyclic_phi) { iz_a[k] = nz; ic_a[k] += (nz - 1) * nxy; }
                        else {
                            const double ox = nx_a[k], oy = ny_a[k];
                            nx_a[k] = ox + margin_small * oy; ny_a[k] = oy - margin_small * ox;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    } else {
                        if (iz_a[k] < nz) { iz_a[k] += 1; ic_a[k] += nxy; }
                        else if (cyclic_phi) { iz_a[k] = 1; ic_a[k] -= (nz - 1) * nxy; }
                        else {
                            const double ox = nx_a[k], oy = ny_a[k];
                            nx_a[k] = ox - margin_small * oy; ny_a[k] = oy + margin_small * ox;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= (1 << k);
                        }
                    }
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(tau, vtau);
    ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
    iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
    iz[0] = iz0; iz[1] = iz1; iz[2] = iz2; iz[3] = iz3;
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)nx; (void)ny; (void)nz; (void)nspec; (void)mirror_eq; (void)cyclic_phi; (void)single_thr;
    (void)rsq; (void)th; (void)ph; (void)topq; (void)dustdens; (void)cumen;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)dxy2; (void)dz2; (void)ener; (void)tau; (void)taupath;
    (void)ka1; (void)ks1; (void)ka2; (void)ks2; (void)icell; (void)ix; (void)iy; (void)iz;
    (void)prev_x; (void)prev_y; (void)prev_z; (void)prev_dz;
    (void)ds_out; (void)dtau_out; (void)aa1_out; (void)aa2_out;
    (void)as1_out; (void)as2_out; (void)icell_next_out;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


/* ============================================================================
 * Fused 4-azimuth AVX2 polarized 2D axisymmetric scattering accumulator
 * (Step 2B: eliminates stack pass buffers, computes 4 azimuths end-to-end in
 *  YMM registers, rotates flight-invariant projections by cell azimuth, and
 *  pre-combines 2-species Mueller matrices in AVX2 over active [j_min..j_max]).
 * ============================================================================ */
void radmc_pol2d_accum_fast_avx2(
    int nrdirs, int nmu, int nspec, int is_pol, int single_step, int soa_stride,
    double ce, double se,
    double fac_seg, double pe, double pq, double pu,
    double d1, double d2,
    const double * __restrict cosp, const double * __restrict sinp,
    const double * __restrict proj0,    /* 15 flight-invariant coeffs: mu, uo, vo, ua, va */
    const double * __restrict col0,     /* 15 flight-invariant vecs: n0, s0, t0, so, to */
    const int * __restrict lut,         /* pol_mu_lut(0:16384), 1-based */
    const double * __restrict mui,      /* scat_mui_grid(1:nmu) */
    const double * __restrict invd,     /* pol_mu_invd(1:nmu-1) */
    const double * __restrict z4_1,     /* zmat4(4, nmu) species 1 */
    const double * __restrict dz4_1,    /* dzmat4(4, nmu-1) species 1 */
    const double * __restrict z4_2,     /* zmat4(4, nmu) species 2 (unused if nspec==1) */
    const double * __restrict dz4_2,    /* dzmat4(4, nmu-1) species 2 */
    double * __restrict dst)            /* AoS (4, nrdirs) if soa_stride==0 else SoA (soa_stride, 3) */
{
    double * __restrict dst_I = dst;
    double * __restrict dst_Q = dst + (size_t)soa_stride;
    double * __restrict dst_U = dst + (size_t)soa_stride * 2;
    const int nmu_m2 = nmu - 2;
    const double mu_a = ce * proj0[0]  - se * proj0[1];
    const double mu_c = ce * proj0[1]  + se * proj0[0];
    const double mu_d = proj0[2];
    const double uo_a = ce * proj0[3]  - se * proj0[4];
    const double uo_c = ce * proj0[4]  + se * proj0[3];
    const double uo_d = proj0[5];
    const double vo_a = ce * proj0[6]  - se * proj0[7];
    const double vo_c = ce * proj0[7]  + se * proj0[6];
    const double vo_d = proj0[8];
    const double ua_a = is_pol ? (ce * proj0[9]  - se * proj0[10]) : 0.0;
    const double ua_c = is_pol ? (ce * proj0[10] + se * proj0[9])  : 0.0;
    const double ua_d = is_pol ? proj0[11] : 0.0;
    const double va_a = is_pol ? (ce * proj0[12] - se * proj0[13]) : 0.0;
    const double va_c = is_pol ? (ce * proj0[13] + se * proj0[12]) : 0.0;
    const double va_d = is_pol ? proj0[14] : 0.0;

    const double scale = (nspec == 1) ? (fac_seg * d1) : fac_seg;
    const double E0 = pe * scale;
    const double Q0 = pq * scale;
    const double U0 = pu * scale;

    double zc4_buf[256 * 4], dzc4_buf[256 * 4];
    const double *za = z4_1;
    const double *zb = dz4_1;
    double e0_eff = E0;

    if (nspec == 2) {
        const double mu_amp = sqrt(mu_a * mu_a + mu_c * mu_c);
        double mu_hi = mu_d + mu_amp; if (mu_hi >  1.0) mu_hi =  1.0; else if (mu_hi < -1.0) mu_hi = -1.0;
        double mu_lo = mu_d - mu_amp; if (mu_lo < -1.0) mu_lo = -1.0; else if (mu_lo >  1.0) mu_lo =  1.0;
        int ib_hi = (int)((1.0 - mu_hi) * 8192.0);
        if (ib_hi < 0) ib_hi = 0; else if (ib_hi > 16384) ib_hi = 16384;
        int ib_lo = (int)((1.0 - mu_lo) * 8192.0);
        if (ib_lo < 0) ib_lo = 0; else if (ib_lo > 16384) ib_lo = 16384;
        int j_min = lut[ib_hi] - 1;
        if (j_min > 0) --j_min;
        int j_max = lut[ib_lo] - 1;
        while (j_max < nmu_m2 && mu_lo < mui[j_max + 1]) ++j_max;
        if (j_max < nmu_m2) ++j_max;

        const double c1 = is_pol ? d1 : (d1 * E0);
        const double c2 = is_pol ? d2 : (d2 * E0);
#if RADMC_AVX2
        const __m256d vc1 = _mm256_set1_pd(c1);
        const __m256d vc2 = _mm256_set1_pd(c2);
        for (int j = j_min; j <= j_max; ++j) {
            const size_t off = (size_t)j * 4;
            _mm256_storeu_pd(zc4_buf + off,
                _mm256_fmadd_pd(vc1, _mm256_loadu_pd(z4_1 + off),
                                _mm256_mul_pd(vc2, _mm256_loadu_pd(z4_2 + off))));
            _mm256_storeu_pd(dzc4_buf + off,
                _mm256_fmadd_pd(vc1, _mm256_loadu_pd(dz4_1 + off),
                                _mm256_mul_pd(vc2, _mm256_loadu_pd(dz4_2 + off))));
        }
#else
        for (int j = j_min; j <= j_max; ++j) {
            const size_t off = (size_t)j * 4;
            for (int m = 0; m < 4; ++m) {
                zc4_buf[off + m]  = c1 * z4_1[off + m]  + c2 * z4_2[off + m];
                dzc4_buf[off + m] = c1 * dz4_1[off + m] + c2 * dz4_2[off + m];
            }
        }
#endif
        za = zc4_buf;
        zb = dzc4_buf;
        if (!is_pol) e0_eff = 1.0;
    }

    int k = 0;
#if RADMC_AVX2
    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vp1    = _mm256_set1_pd(1.0);
    const __m256d vm1    = _mm256_set1_pd(-1.0);
    const __m256d vsc    = _mm256_set1_pd(8192.0);
    const __m256d v1e_14 = _mm256_set1_pd(1.0e-14);
    const __m256d v1e_30 = _mm256_set1_pd(1.0e-30);
    const __m256d v_mu_a = _mm256_set1_pd(mu_a), v_mu_c = _mm256_set1_pd(mu_c), v_mu_d = _mm256_set1_pd(mu_d);
    const __m256d v_uo_a = _mm256_set1_pd(uo_a), v_uo_c = _mm256_set1_pd(uo_c), v_uo_d = _mm256_set1_pd(uo_d);
    const __m256d v_vo_a = _mm256_set1_pd(vo_a), v_vo_c = _mm256_set1_pd(vo_c), v_vo_d = _mm256_set1_pd(vo_d);

    if (is_pol) {
        const __m256d v_ua_a = _mm256_set1_pd(ua_a), v_ua_c = _mm256_set1_pd(ua_c), v_ua_d = _mm256_set1_pd(ua_d);
        const __m256d v_va_a = _mm256_set1_pd(va_a), v_va_c = _mm256_set1_pd(va_c), v_va_d = _mm256_set1_pd(va_d);
        const __m256d vE0 = _mm256_set1_pd(E0);
        const __m256d vQ0 = _mm256_set1_pd(Q0);
        const __m256d vU0 = _mm256_set1_pd(U0);

        for (; k + 4 <= nrdirs; k += 4) {
            const __m256d ck  = _mm256_loadu_pd(cosp + k);
            const __m256d sk  = _mm256_loadu_pd(sinp + k);
            const __m256d vmu = _mm256_max_pd(vm1, _mm256_min_pd(vp1,
                _mm256_fmadd_pd(v_mu_a, ck, _mm256_fmadd_pd(v_mu_c, sk, v_mu_d))));
            __m128i ib4 = _mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_sub_pd(vp1, vmu), vsc));
            ib4 = _mm_max_epi32(_mm_setzero_si128(), _mm_min_epi32(_mm_set1_epi32(16384), ib4));

            const __m256d uo   = _mm256_fmadd_pd(v_uo_a, ck, _mm256_fmadd_pd(v_uo_c, sk, v_uo_d));
            const __m256d vo   = _mm256_fmadd_pd(v_vo_a, ck, _mm256_fmadd_pd(v_vo_c, sk, v_vo_d));
            const __m256d uo2  = _mm256_mul_pd(uo, uo);
            const __m256d vo2  = _mm256_mul_pd(vo, vo);
            const __m256d slen = _mm256_add_pd(uo2, vo2);
            const int col_mask = _mm256_movemask_pd(_mm256_cmp_pd(slen, v1e_14, _CMP_LT_OQ));
            const __m256d invs = _mm256_div_pd(vp1, _mm256_max_pd(slen, v1e_30));
            __m256d vc2o = _mm256_mul_pd(_mm256_sub_pd(uo2, vo2), invs);
            __m256d vs2o = _mm256_mul_pd(_mm256_add_pd(uo, uo), _mm256_mul_pd(vo, invs));

            const __m256d ua = _mm256_fmadd_pd(v_ua_a, ck, _mm256_fmadd_pd(v_ua_c, sk, v_ua_d));
            const __m256d va = _mm256_fmadd_pd(v_va_a, ck, _mm256_fmadd_pd(v_va_c, sk, v_va_d));
            const __m256d c2 = _mm256_mul_pd(_mm256_fmsub_pd(ua, ua, _mm256_mul_pd(va, va)), invs);
            const __m256d s2 = _mm256_mul_pd(_mm256_add_pd(ua, ua), _mm256_mul_pd(va, invs));
            __m256d vqin = _mm256_fmadd_pd(vQ0, c2, _mm256_mul_pd(vU0, s2));
            __m256d vuin = _mm256_fnmadd_pd(vQ0, s2, _mm256_mul_pd(vU0, c2));

            if (__builtin_expect(col_mask != 0, 0)) {
                const double rn0[3] = { ce*col0[0] + se*col0[1], -se*col0[0] + ce*col0[1], col0[2] };
                const double rs0[3] = { ce*col0[3] + se*col0[4], -se*col0[3] + ce*col0[4], col0[5] };
                const double rt0[3] = { ce*col0[6] + se*col0[7], -se*col0[6] + ce*col0[7], col0[8] };
                double c2o_a[4], s2o_a[4], qin_a[4], uin_a[4];
                _mm256_storeu_pd(c2o_a, vc2o); _mm256_storeu_pd(s2o_a, vs2o);
                _mm256_storeu_pd(qin_a, vqin); _mm256_storeu_pd(uin_a, vuin);
                for (int m = 0; m < 4; ++m) {
                    if (col_mask & (1 << m)) {
                        pol2d_collinear_lane(cosp[k + m], sinp[k + m], 1, rn0, rs0, rt0,
                                             col0 + 9, col0 + 12, Q0, U0,
                                             &c2o_a[m], &s2o_a[m], &qin_a[m], &uin_a[m]);
                    }
                }
                vc2o = _mm256_loadu_pd(c2o_a); vs2o = _mm256_loadu_pd(s2o_a);
                vqin = _mm256_loadu_pd(qin_a); vuin = _mm256_loadu_pd(uin_a);
            }

            int j0 = lut[_mm_cvtsi128_si32(ib4)] - 1;
            int j1 = lut[_mm_extract_epi32(ib4, 1)] - 1;
            int j2 = lut[_mm_extract_epi32(ib4, 2)] - 1;
            int j3 = lut[_mm_extract_epi32(ib4, 3)] - 1;
            if (single_step) {
                const __m256d vmui1 = _mm256_set_pd(mui[j3 + 1], mui[j2 + 1], mui[j1 + 1], mui[j0 + 1]);
                const int inc_m = _mm256_movemask_pd(_mm256_cmp_pd(vmu, vmui1, _CMP_LT_OQ));
                j0 += ((inc_m & 1) != 0) & (j0 < nmu_m2);
                j1 += ((inc_m & 2) != 0) & (j1 < nmu_m2);
                j2 += ((inc_m & 4) != 0) & (j2 < nmu_m2);
                j3 += ((inc_m & 8) != 0) & (j3 < nmu_m2);
            } else {
                double mu_a4[4];
                _mm256_storeu_pd(mu_a4, vmu);
                while (j0 < nmu_m2 && mu_a4[0] < mui[j0 + 1]) ++j0;
                while (j1 < nmu_m2 && mu_a4[1] < mui[j1 + 1]) ++j1;
                while (j2 < nmu_m2 && mu_a4[2] < mui[j2 + 1]) ++j2;
                while (j3 < nmu_m2 && mu_a4[3] < mui[j3 + 1]) ++j3;
            }
            const __m256d vmui  = _mm256_set_pd(mui[j3],  mui[j2],  mui[j1],  mui[j0]);
            const __m256d vinvd = _mm256_set_pd(invd[j3], invd[j2], invd[j1], invd[j0]);
            const __m256d veps  = _mm256_max_pd(vzero, _mm256_min_pd(vp1,
                _mm256_mul_pd(_mm256_sub_pd(vmu, vmui), vinvd)));
            const __m128d eps_lo = _mm256_castpd256_pd128(veps);
            const __m128d eps_hi = _mm256_extractf128_pd(veps, 1);

            /* Interpolate 4 rows of [z11, z12, z22, z33] & 4x4 AVX2 transpose (zero STLF!) */
            const __m256d zr0 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(eps_lo),
                _mm256_loadu_pd(zb + (size_t)j0 * 4), _mm256_loadu_pd(za + (size_t)j0 * 4));
            const __m256d zr1 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(_mm_unpackhi_pd(eps_lo, eps_lo)),
                _mm256_loadu_pd(zb + (size_t)j1 * 4), _mm256_loadu_pd(za + (size_t)j1 * 4));
            const __m256d zr2 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(eps_hi),
                _mm256_loadu_pd(zb + (size_t)j2 * 4), _mm256_loadu_pd(za + (size_t)j2 * 4));
            const __m256d zr3 = _mm256_fmadd_pd(_mm256_broadcastsd_pd(_mm_unpackhi_pd(eps_hi, eps_hi)),
                _mm256_loadu_pd(zb + (size_t)j3 * 4), _mm256_loadu_pd(za + (size_t)j3 * 4));
            const __m256d zt0 = _mm256_unpacklo_pd(zr0, zr1);
            const __m256d zt1 = _mm256_unpackhi_pd(zr0, zr1);
            const __m256d zt2 = _mm256_unpacklo_pd(zr2, zr3);
            const __m256d zt3 = _mm256_unpackhi_pd(zr2, zr3);
            const __m256d vz11 = _mm256_permute2f128_pd(zt0, zt2, 0x20);
            const __m256d vz12 = _mm256_permute2f128_pd(zt1, zt3, 0x20);
            const __m256d vz22 = _mm256_permute2f128_pd(zt0, zt2, 0x31);
            const __m256d vz33 = _mm256_permute2f128_pd(zt1, zt3, 0x31);

            const __m256d vs1 = _mm256_fmadd_pd(vz12, vqin, _mm256_mul_pd(vz11, vE0));
            const __m256d vsq = _mm256_fmadd_pd(vz22, vqin, _mm256_mul_pd(vz12, vE0));
            const __m256d vsu = _mm256_mul_pd(vz33, vuin);
            const __m256d voq = _mm256_fmadd_pd(vsq, vc2o, _mm256_mul_pd(vsu, vs2o));
            const __m256d vou = _mm256_fnmadd_pd(vsq, vs2o, _mm256_mul_pd(vsu, vc2o));

            if (soa_stride > 0) {
                _mm256_storeu_pd(dst_I + k, _mm256_add_pd(_mm256_loadu_pd(dst_I + k), vs1));
                _mm256_storeu_pd(dst_Q + k, _mm256_add_pd(_mm256_loadu_pd(dst_Q + k), voq));
                _mm256_storeu_pd(dst_U + k, _mm256_add_pd(_mm256_loadu_pd(dst_U + k), vou));
            } else {
                const __m256d ot0 = _mm256_unpacklo_pd(vs1, voq);
                const __m256d ot1 = _mm256_unpackhi_pd(vs1, voq);
                const __m256d ot2 = _mm256_unpacklo_pd(vou, vzero);
                const __m256d ot3 = _mm256_unpackhi_pd(vou, vzero);
                double *dp = dst + (size_t)k * 4;
                _mm256_storeu_pd(dp +  0, _mm256_add_pd(_mm256_loadu_pd(dp +  0), _mm256_permute2f128_pd(ot0, ot2, 0x20)));
                _mm256_storeu_pd(dp +  4, _mm256_add_pd(_mm256_loadu_pd(dp +  4), _mm256_permute2f128_pd(ot1, ot3, 0x20)));
                _mm256_storeu_pd(dp +  8, _mm256_add_pd(_mm256_loadu_pd(dp +  8), _mm256_permute2f128_pd(ot0, ot2, 0x31)));
                _mm256_storeu_pd(dp + 12, _mm256_add_pd(_mm256_loadu_pd(dp + 12), _mm256_permute2f128_pd(ot1, ot3, 0x31)));
            }
        }
    } else {
        const __m256d vE0 = _mm256_set1_pd(e0_eff);
        for (; k + 4 <= nrdirs; k += 4) {
            const __m256d ck  = _mm256_loadu_pd(cosp + k);
            const __m256d sk  = _mm256_loadu_pd(sinp + k);
            const __m256d vmu = _mm256_max_pd(vm1, _mm256_min_pd(vp1,
                _mm256_fmadd_pd(v_mu_a, ck, _mm256_fmadd_pd(v_mu_c, sk, v_mu_d))));
            __m128i ib4 = _mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_sub_pd(vp1, vmu), vsc));
            ib4 = _mm_max_epi32(_mm_setzero_si128(), _mm_min_epi32(_mm_set1_epi32(16384), ib4));

            const __m256d uo   = _mm256_fmadd_pd(v_uo_a, ck, _mm256_fmadd_pd(v_uo_c, sk, v_uo_d));
            const __m256d vo   = _mm256_fmadd_pd(v_vo_a, ck, _mm256_fmadd_pd(v_vo_c, sk, v_vo_d));
            const __m256d uo2  = _mm256_mul_pd(uo, uo);
            const __m256d vo2  = _mm256_mul_pd(vo, vo);
            const __m256d slen = _mm256_add_pd(uo2, vo2);
            const int col_mask = _mm256_movemask_pd(_mm256_cmp_pd(slen, v1e_14, _CMP_LT_OQ));
            const __m256d invs = _mm256_div_pd(vp1, _mm256_max_pd(slen, v1e_30));
            __m256d vc2o = _mm256_mul_pd(_mm256_sub_pd(uo2, vo2), invs);
            __m256d vs2o = _mm256_mul_pd(_mm256_add_pd(uo, uo), _mm256_mul_pd(vo, invs));

            if (__builtin_expect(col_mask != 0, 0)) {
                const double rn0[3] = { ce*col0[0] + se*col0[1], -se*col0[0] + ce*col0[1], col0[2] };
                double c2o_a[4], s2o_a[4], qd, ud;
                _mm256_storeu_pd(c2o_a, vc2o); _mm256_storeu_pd(s2o_a, vs2o);
                for (int m = 0; m < 4; ++m) {
                    if (col_mask & (1 << m)) {
                        pol2d_collinear_lane(cosp[k + m], sinp[k + m], 0, rn0, rn0, rn0,
                                             col0 + 9, col0 + 12, 0.0, 0.0,
                                             &c2o_a[m], &s2o_a[m], &qd, &ud);
                    }
                }
                vc2o = _mm256_loadu_pd(c2o_a); vs2o = _mm256_loadu_pd(s2o_a);
            }

            int j0 = lut[_mm_cvtsi128_si32(ib4)] - 1;
            int j1 = lut[_mm_extract_epi32(ib4, 1)] - 1;
            int j2 = lut[_mm_extract_epi32(ib4, 2)] - 1;
            int j3 = lut[_mm_extract_epi32(ib4, 3)] - 1;
            if (single_step) {
                const __m256d vmui1 = _mm256_set_pd(mui[j3 + 1], mui[j2 + 1], mui[j1 + 1], mui[j0 + 1]);
                const int inc_m = _mm256_movemask_pd(_mm256_cmp_pd(vmu, vmui1, _CMP_LT_OQ));
                j0 += ((inc_m & 1) != 0) & (j0 < nmu_m2);
                j1 += ((inc_m & 2) != 0) & (j1 < nmu_m2);
                j2 += ((inc_m & 4) != 0) & (j2 < nmu_m2);
                j3 += ((inc_m & 8) != 0) & (j3 < nmu_m2);
            } else {
                double mu_a4[4];
                _mm256_storeu_pd(mu_a4, vmu);
                while (j0 < nmu_m2 && mu_a4[0] < mui[j0 + 1]) ++j0;
                while (j1 < nmu_m2 && mu_a4[1] < mui[j1 + 1]) ++j1;
                while (j2 < nmu_m2 && mu_a4[2] < mui[j2 + 1]) ++j2;
                while (j3 < nmu_m2 && mu_a4[3] < mui[j3 + 1]) ++j3;
            }
            const __m256d vmui  = _mm256_set_pd(mui[j3],  mui[j2],  mui[j1],  mui[j0]);
            const __m256d vinvd = _mm256_set_pd(invd[j3], invd[j2], invd[j1], invd[j0]);
            const __m256d veps  = _mm256_max_pd(vzero, _mm256_min_pd(vp1,
                _mm256_mul_pd(_mm256_sub_pd(vmu, vmui), vinvd)));
            const __m128d eps_lo = _mm256_castpd256_pd128(veps);
            const __m128d eps_hi = _mm256_extractf128_pd(veps, 1);

            /* Load only [z11, z12] (128-bit) for the 4 lanes (zero STLF!) */
            const __m128d p0 = _mm_fmadd_pd(_mm_unpacklo_pd(eps_lo, eps_lo), _mm_loadu_pd(zb + (size_t)j0 * 4), _mm_loadu_pd(za + (size_t)j0 * 4));
            const __m128d p1 = _mm_fmadd_pd(_mm_unpackhi_pd(eps_lo, eps_lo), _mm_loadu_pd(zb + (size_t)j1 * 4), _mm_loadu_pd(za + (size_t)j1 * 4));
            const __m128d p2 = _mm_fmadd_pd(_mm_unpacklo_pd(eps_hi, eps_hi), _mm_loadu_pd(zb + (size_t)j2 * 4), _mm_loadu_pd(za + (size_t)j2 * 4));
            const __m128d p3 = _mm_fmadd_pd(_mm_unpackhi_pd(eps_hi, eps_hi), _mm_loadu_pd(zb + (size_t)j3 * 4), _mm_loadu_pd(za + (size_t)j3 * 4));
            __m256d vs1 = _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_unpacklo_pd(p0, p1)), _mm_unpacklo_pd(p2, p3), 1);
            __m256d vsq = _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_unpackhi_pd(p0, p1)), _mm_unpackhi_pd(p2, p3), 1);
            if (nspec == 1) {
                vs1 = _mm256_mul_pd(vs1, vE0);
                vsq = _mm256_mul_pd(vsq, vE0);
            }
            const __m256d voq = _mm256_mul_pd(vsq, vc2o);
            const __m256d vou = _mm256_sub_pd(vzero, _mm256_mul_pd(vsq, vs2o));

            if (soa_stride > 0) {
                _mm256_storeu_pd(dst_I + k, _mm256_add_pd(_mm256_loadu_pd(dst_I + k), vs1));
                _mm256_storeu_pd(dst_Q + k, _mm256_add_pd(_mm256_loadu_pd(dst_Q + k), voq));
                _mm256_storeu_pd(dst_U + k, _mm256_add_pd(_mm256_loadu_pd(dst_U + k), vou));
            } else {
                const __m256d ot0 = _mm256_unpacklo_pd(vs1, voq);
                const __m256d ot1 = _mm256_unpackhi_pd(vs1, voq);
                const __m256d ot2 = _mm256_unpacklo_pd(vou, vzero);
                const __m256d ot3 = _mm256_unpackhi_pd(vou, vzero);
                double *dp = dst + (size_t)k * 4;
                _mm256_storeu_pd(dp +  0, _mm256_add_pd(_mm256_loadu_pd(dp +  0), _mm256_permute2f128_pd(ot0, ot2, 0x20)));
                _mm256_storeu_pd(dp +  4, _mm256_add_pd(_mm256_loadu_pd(dp +  4), _mm256_permute2f128_pd(ot1, ot3, 0x20)));
                _mm256_storeu_pd(dp +  8, _mm256_add_pd(_mm256_loadu_pd(dp +  8), _mm256_permute2f128_pd(ot0, ot2, 0x31)));
                _mm256_storeu_pd(dp + 12, _mm256_add_pd(_mm256_loadu_pd(dp + 12), _mm256_permute2f128_pd(ot1, ot3, 0x31)));
            }
        }
    }
#endif

    for (; k < nrdirs; ++k) {
        const double ck = cosp[k], sk = sinp[k];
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
            const double rn0[3] = { ce*col0[0] + se*col0[1], -se*col0[0] + ce*col0[1], col0[2] };
            const double rs0[3] = { ce*col0[3] + se*col0[4], -se*col0[3] + ce*col0[4], col0[5] };
            const double rt0[3] = { ce*col0[6] + se*col0[7], -se*col0[6] + ce*col0[7], col0[8] };
            pol2d_collinear_lane(ck, sk, is_pol, rn0, rs0, rt0, col0 + 9, col0 + 12, Q0, U0,
                                 &c2o, &s2o, &qin, &uin);
        }
        int ib = (int)((1.0 - mv) * 8192.0);
        if (ib < 0) ib = 0; else if (ib > 16384) ib = 16384;
        int jlo = lut[ib] - 1;
        if (single_step) jlo += (jlo < nmu_m2 && mv < mui[jlo + 1]);
        else             while (jlo < nmu_m2 && mv < mui[jlo + 1]) ++jlo;
        double eps = (mv - mui[jlo]) * invd[jlo];
        if (eps < 0.0) eps = 0.0; else if (eps > 1.0) eps = 1.0;
        const double *z0 = za + (size_t)jlo * 4;
        const double *dz = zb + (size_t)jlo * 4;
        double oI, oQ, oU;
        if (is_pol) {
            const double z11 = z0[0] + eps * dz[0];
            const double z12 = z0[1] + eps * dz[1];
            const double z22 = z0[2] + eps * dz[2];
            const double z33 = z0[3] + eps * dz[3];
            oI = z11 * E0 + z12 * qin;
            const double sq = z12 * E0 + z22 * qin;
            const double su = z33 * uin;
            oQ =  sq * c2o + su * s2o;
            oU = -sq * s2o + su * c2o;
        } else {
            oI = (z0[0] + eps * dz[0]) * e0_eff;
            const double sq = (z0[1] + eps * dz[1]) * e0_eff;
            oQ =  sq * c2o;
            oU = -sq * s2o;
        }
        if (soa_stride > 0) {
            dst_I[k] += oI;
            dst_Q[k] += oQ;
            dst_U[k] += oU;
        } else {
            double *dp = dst + (size_t)k * 4;
            dp[0] += oI;
            dp[1] += oQ;
            dp[2] += oU;
        }
    }
}


/* ============================================================================
 * 4-photon AVX2 scattering Monte Carlo walkers (Step 2A)
 * Supports scattering_mode = 1 (nst=1), 4 (nst=4), and 5 (nst=4, full Stokes)
 * with nrdirs == 1, nspec <= 2, thread-private tbuf, and precomputed cell_cache.
 * ============================================================================ */
#if RADMC_AVX2
static inline void scat4_compute_attenuation(
    __m256d vdtauabs, __m256d *vxpt_out, __m256d *vxxt_out)
{
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d vthrd = _mm256_set1_pd(1.0 / 3.0);
    const __m256d v1e_5 = _mm256_set1_pd(1.0e-5);
    const __m256d m_big = _mm256_cmp_pd(vdtauabs, v1e_5, _CMP_GT_OQ);
    const int big_bits  = _mm256_movemask_pd(m_big);

    const __m256d vt1   = _mm256_fnmadd_pd(vdtauabs, vthrd, vone);
    const __m256d vxxt_t = _mm256_fnmadd_pd(_mm256_mul_pd(vhalf, vdtauabs), vt1, vone);
    const __m256d vxpt_t = _mm256_fnmadd_pd(vdtauabs, vxxt_t, vone);

    if (big_bits == 0) {
        *vxpt_out = vxpt_t;
        *vxxt_out = vxxt_t;
        return;
    }
    const __m256d vxpt_e = exp_neg_avx2_pd(vdtauabs);
    const __m256d vdsafe = _mm256_max_pd(vdtauabs, _mm256_set1_pd(1.0e-30));
    const __m256d vxxt_e = _mm256_div_pd(_mm256_sub_pd(vone, vxpt_e), vdsafe);
    if (big_bits == 15) {
        *vxpt_out = vxpt_e;
        *vxxt_out = vxxt_e;
    } else {
        *vxpt_out = _mm256_blendv_pd(vxpt_t, vxpt_e, m_big);
        *vxxt_out = _mm256_blendv_pd(vxxt_t, vxxt_e, m_big);
    }
}

static inline void scat4_deposit_tbuf(
    int scat_mode, int nspec,
    const int ic_a[4],
    __m256d vstep_ds, __m256d vstep_dtau, __m256d vinv_vol,
    __m256d vener, __m256d vpe, __m256d vxxt,
    const double * __restrict dustdens,
    const __m256d vpu1[4], const __m256d vpu2[4],
    double * __restrict tbuf)
{
    if (scat_mode == 1) {
        const __m256d vinv4pi = _mm256_set1_pd(0.079577471545947667884441881686257181);
        const __m256d vsc = _mm256_mul_pd(
            _mm256_mul_pd(vstep_dtau, _mm256_mul_pd(vener, vxxt)),
            _mm256_mul_pd(vinv_vol, vinv4pi));
        double sc_a[4];
        _mm256_storeu_pd(sc_a, vsc);
        tbuf[ic_a[0] - 1] += sc_a[0];
        tbuf[ic_a[1] - 1] += sc_a[1];
        tbuf[ic_a[2] - 1] += sc_a[2];
        tbuf[ic_a[3] - 1] += sc_a[3];
    } else {
        const __m256d vbase = (scat_mode == 4) ? vener : vpe;
        const __m256d vfac  = _mm256_mul_pd(
            _mm256_mul_pd(vbase, vxxt),
            _mm256_mul_pd(vstep_ds, vinv_vol));
        double fac_a[4];
        _mm256_storeu_pd(fac_a, vfac);
        if (nspec == 1) {
            for (int k = 0; k < 4; ++k) {
                const size_t ic0 = (size_t)(ic_a[k] - 1);
                const __m256d vd1 = _mm256_set1_pd(dustdens[ic0] * fac_a[k]);
                double *dp = tbuf + ic0 * 4;
                _mm256_storeu_pd(dp, _mm256_fmadd_pd(vd1, vpu1[k], _mm256_loadu_pd(dp)));
            }
        } else {
            for (int k = 0; k < 4; ++k) {
                const size_t ic0 = (size_t)(ic_a[k] - 1);
                const __m256d vd1 = _mm256_set1_pd(dustdens[2 * ic0]     * fac_a[k]);
                const __m256d vd2 = _mm256_set1_pd(dustdens[2 * ic0 + 1] * fac_a[k]);
                double *dp = tbuf + ic0 * 4;
                __m256d acc = _mm256_loadu_pd(dp);
                acc = _mm256_fmadd_pd(vd1, vpu1[k], acc);
                acc = _mm256_fmadd_pd(vd2, vpu2[k], acc);
                _mm256_storeu_pd(dp, acc);
            }
        }
    }
}
#endif

int radmc_mc_scat4_spher3d_avx2(
    int nx, int ny, int nz, int nspec, int scat_mode, int mirror_eq, int cyclic_phi,
    const double * __restrict rsq,
    const double * __restrict th,
    const double * __restrict ph,
    const int * __restrict topq,
    const double * __restrict dustdens,
    const double * __restrict cell_cache,
    const double * __restrict pu1_in,
    const double * __restrict pu2_in,
    double * __restrict tbuf,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    double * __restrict ener, const double * __restrict ener_lim,
    double * __restrict pe, double * __restrict pq, double * __restrict pu, double * __restrict pv,
    double * __restrict tau, const double * __restrict taupath,
    int * __restrict icell, int * __restrict ix, int * __restrict iy, int * __restrict iz,
    int * __restrict status_out)
{
    const double margin_small = 5.0e-12;
    const double small_val    = 1.0e-12;
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vone   = _mm256_set1_pd(1.0);
    const __m256d vtwo   = _mm256_set1_pd(2.0);
    const __m256d v1e50  = _mm256_set1_pd(1.0e50);
    const __m256d vsmall = _mm256_set1_pd(small_val);
    const __m256d vnsm   = _mm256_set1_pd(-small_val);
    const int nxy        = nx * ny;

    __m256d vx       = _mm256_loadu_pd(rx);
    __m256d vy       = _mm256_loadu_pd(ry);
    __m256d vz       = _mm256_loadu_pd(rz);
    const __m256d vdx   = _mm256_loadu_pd(rdx);
    const __m256d vdy   = _mm256_loadu_pd(rdy);
    __m256d vdz         = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    __m256d vener       = _mm256_loadu_pd(ener);
    const __m256d vener_lim = _mm256_loadu_pd(ener_lim);
    __m256d vpe = (scat_mode == 5) ? _mm256_loadu_pd(pe) : vzero;
    __m256d vpq = (scat_mode == 5) ? _mm256_loadu_pd(pq) : vzero;
    __m256d vpu = (scat_mode == 5) ? _mm256_loadu_pd(pu) : vzero;
    __m256d vpv = (scat_mode == 5) ? _mm256_loadu_pd(pv) : vzero;
    __m256d vtau        = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);

    __m256d vpu1[4], vpu2[4];
    if (scat_mode >= 4) {
        for (int k = 0; k < 4; ++k) {
            vpu1[k] = _mm256_loadu_pd(pu1_in + k * 4);
            vpu2[k] = (nspec == 2) ? _mm256_loadu_pd(pu2_in + k * 4) : vzero;
        }
    }

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];
    int ix0 = ix[0], ix1 = ix[1], ix2 = ix[2], ix3 = ix[3];
    int iy0 = iy[0], iy1 = iy[1], iy2 = iy[2], iy3 = iy[3];
    int iz0 = iz[0], iz1 = iz[1], iz2 = iz[2], iz3 = iz[3];

    for (int step = 0; step < 100000; ++step) {
        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4] = {
            (hit_in_bits & 1) ? 1 : 2, (hit_in_bits & 2) ? 1 : 2,
            (hit_in_bits & 4) ? 1 : 2, (hit_in_bits & 8) ? 1 : 2
        };

        /* Theta cones */
        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);
        const int tq_arr[4] = { topq[iy0 - 1], topq[iy1 - 1], topq[iy2 - 1], topq[iy3 - 1] };

        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits  = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq   = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
            }
        }
        {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));
            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                }
            }
        }
        if (ct2_zero_bits != 15) {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));
            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                }
            }
        }

        /* Phi planes */
        {
            const __m256d pr0 = _mm256_loadu_pd(ph + (size_t)(iz0 - 1) * 4);
            const __m256d pr1 = _mm256_loadu_pd(ph + (size_t)(iz1 - 1) * 4);
            const __m256d pr2 = _mm256_loadu_pd(ph + (size_t)(iz2 - 1) * 4);
            const __m256d pr3 = _mm256_loadu_pd(ph + (size_t)(iz3 - 1) * 4);
            const __m256d pt0 = _mm256_unpacklo_pd(pr0, pr1);
            const __m256d pt1 = _mm256_unpackhi_pd(pr0, pr1);
            const __m256d pt2 = _mm256_unpacklo_pd(pr2, pr3);
            const __m256d pt3 = _mm256_unpackhi_pd(pr2, pr3);
            const __m256d vsp1 = _mm256_permute2f128_pd(pt0, pt2, 0x20);
            const __m256d vcp1 = _mm256_permute2f128_pd(pt1, pt3, 0x20);
            const __m256d vsp2 = _mm256_permute2f128_pd(pt0, pt2, 0x31);
            const __m256d vcp2 = _mm256_permute2f128_pd(pt1, pt3, 0x31);
            const __m256d m_big = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);

            const __m256d vd2_1 = _mm256_fmsub_pd(vdy, vcp1, _mm256_mul_pd(vdx, vsp1));
            const __m256d vd1_1 = _mm256_fmsub_pd(vx, vsp1, _mm256_mul_pd(vy, vcp1));
            const __m256d m_p1  = _mm256_and_pd(
                _mm256_and_pd(_mm256_cmp_pd(vd2_1, vnsm, _CMP_LT_OQ), _mm256_cmp_pd(vd1_1, vzero, _CMP_LE_OQ)),
                _mm256_or_pd(m_big, _mm256_cmp_pd(vd1_1, _mm256_mul_pd(vcross_ds, vd2_1), _CMP_GT_OQ)));
            if (_mm256_movemask_pd(m_p1)) {
                const __m256d vdsp1 = _mm256_div_pd(vd1_1, _mm256_blendv_pd(vone, vd2_1, m_p1));
                const __m256d m_w1  = _mm256_and_pd(m_p1, _mm256_cmp_pd(vdsp1, vcross_ds, _CMP_LT_OQ));
                const int w1 = _mm256_movemask_pd(m_w1);
                if (w1) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vdsp1, m_w1);
                    for (int k = 0; k < 4; ++k) if (w1 & (1 << k)) icr[k] = 5;
                }
            }

            const __m256d vd2_2 = _mm256_fmsub_pd(vdy, vcp2, _mm256_mul_pd(vdx, vsp2));
            const __m256d vd1_2 = _mm256_fmsub_pd(vx, vsp2, _mm256_mul_pd(vy, vcp2));
            const __m256d m_p2  = _mm256_and_pd(
                _mm256_and_pd(_mm256_cmp_pd(vd2_2, vsmall, _CMP_GT_OQ), _mm256_cmp_pd(vd1_2, vzero, _CMP_GE_OQ)),
                _mm256_or_pd(_mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ),
                             _mm256_cmp_pd(vd1_2, _mm256_mul_pd(vcross_ds, vd2_2), _CMP_LT_OQ)));
            if (_mm256_movemask_pd(m_p2)) {
                const __m256d vdsp2 = _mm256_div_pd(vd1_2, _mm256_blendv_pd(vone, vd2_2, m_p2));
                const __m256d m_w2  = _mm256_and_pd(m_p2, _mm256_cmp_pd(vdsp2, vcross_ds, _CMP_LT_OQ));
                const int w2 = _mm256_movemask_pd(m_w2);
                if (w2) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vdsp2, m_w2);
                    for (int k = 0; k < 4; ++k) if (w2 & (1 << k)) icr[k] = 6;
                }
            }
        }

        /* Gather cached (aa_tot, as_tot, inv_vol) */
        const size_t c0 = (size_t)(ic0 - 1) * 3, c1 = (size_t)(ic1 - 1) * 3;
        const size_t c2 = (size_t)(ic2 - 1) * 3, c3 = (size_t)(ic3 - 1) * 3;
        const __m256d vaa   = _mm256_set_pd(cell_cache[c3],     cell_cache[c2],     cell_cache[c1],     cell_cache[c0]);
        const __m256d vas   = _mm256_set_pd(cell_cache[c3 + 1], cell_cache[c2 + 1], cell_cache[c1 + 1], cell_cache[c0 + 1]);
        const __m256d vinvv = _mm256_set_pd(cell_cache[c3 + 2], cell_cache[c2 + 2], cell_cache[c1 + 2], cell_cache[c0 + 2]);

        const __m256d vdtau     = _mm256_mul_pd(vas, vcross_ds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const __m256d m_ev      = _mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ);
        const int ev_mask       = _mm256_movemask_pd(m_ev);
        const int ic_a_cur[4]   = { ic0, ic1, ic2, ic3 };

        if (ev_mask == 0) {
            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vcross_ds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vcross_ds, vdtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx = _mm256_fmadd_pd(vcross_ds, vdx, vx);
            const __m256d vny = _mm256_fmadd_pd(vcross_ds, vdy, vy);
            const __m256d vnz = _mm256_fmadd_pd(vcross_ds, vdz, vz);
            vtau = vtau_next;

            double nx_a[4], ny_a[4], nz_a[4];
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = dead_bits, dz_changed = 0, pos_changed = 0;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                const int tq = tq_arr[k];
                if (tq) { if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
                else    { if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
                const int is_eq = ((ct2_zero_bits & bit) != 0) && (icr[k] == (tq ? 4 : 3));
                if (is_eq) {
                    nz_a[k] = 0.0; pos_changed = 1;
                    if (mirror_eq) { rdz[k] = fabs(rdz[k]); dz_changed = 1; }
                }
                const int c = icr[k];
                if (c == 1) {
                    if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                    else {
                        const double d = 1.0 - margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                } else if (c == 2) {
                    if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                    else {
                        const double d = 1.0 + margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 2; stop_mask |= bit;
                    }
                } else if (c == 3) {
                    if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                    else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                } else if (c == 4) {
                    if (is_eq && mirror_eq) { /* stay */ }
                    else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                    else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                } else if (c == 5) {
                    if (iz_a[k] > 1) { iz_a[k] -= 1; ic_a[k] -= nxy; }
                    else if (cyclic_phi) { iz_a[k] = nz; ic_a[k] += (nz - 1) * nxy; }
                    else {
                        const double ox = nx_a[k], oy = ny_a[k];
                        nx_a[k] = ox + margin_small * oy; ny_a[k] = oy - margin_small * ox;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                } else {
                    if (iz_a[k] < nz) { iz_a[k] += 1; ic_a[k] += nxy; }
                    else if (cyclic_phi) { iz_a[k] = 1; ic_a[k] -= (nz - 1) * nxy; }
                    else {
                        const double ox = nx_a[k], oy = ny_a[k];
                        nx_a[k] = ox - margin_small * oy; ny_a[k] = oy + margin_small * ox;
                        ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                }
                if (dead_bits & bit) status_out[k] = 2;
            }

            if (stop_mask != 0) {
                for (int k = 0; k < 4; ++k) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
                _mm256_storeu_pd(ener, vener);
                if (scat_mode == 5) {
                    _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                    _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
                }
                _mm256_storeu_pd(tau, vtau);
                return stop_mask;
            }
            if (pos_changed) {
                vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a);
            } else {
                vx = vnx; vy = vny; vz = vnz;
            }
            if (dz_changed) vdz = _mm256_loadu_pd(rdz);
            ix0 = ix_a[0]; ix1 = ix_a[1]; ix2 = ix_a[2]; ix3 = ix_a[3];
            iy0 = iy_a[0]; iy1 = iy_a[1]; iy2 = iy_a[2]; iy3 = iy_a[3];
            iz0 = iz_a[0]; iz1 = iz_a[1]; iz2 = iz_a[2]; iz3 = iz_a[3];
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            const __m256d vdt_ev  = _mm256_sub_pd(vtaupath, vtau);
            const __m256d vds_ev  = _mm256_div_pd(vdt_ev, _mm256_max_pd(vas, _mm256_set1_pd(1.0e-300)));
            const __m256d vstep_ds   = _mm256_blendv_pd(vcross_ds, vds_ev, m_ev);
            const __m256d vstep_dtau = _mm256_blendv_pd(vdtau, vdt_ev, m_ev);

            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vstep_ds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vstep_ds, vstep_dtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx = _mm256_fmadd_pd(vstep_ds, vdx, vx);
            const __m256d vny = _mm256_fmadd_pd(vstep_ds, vdy, vy);
            const __m256d vnz = _mm256_fmadd_pd(vstep_ds, vdz, vz);

            double nx_a[4], ny_a[4], nz_a[4], tau_n[4];
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            _mm256_storeu_pd(tau_n, vtau_next);
            _mm256_storeu_pd(ener, vener);
            if (scat_mode == 5) {
                _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
            }

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = ev_mask | dead_bits;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (ev_mask & bit) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                    tau[k] = 0.0;
                    status_out[k] = (dead_bits & bit) ? 2 : 1;
                } else {
                    tau[k] = tau_n[k];
                    const int tq = tq_arr[k];
                    if (tq) { if (nz_a[k] < 0.0) nz_a[k] = 0.0; }
                    else    { if (nz_a[k] > 0.0) nz_a[k] = 0.0; }
                    const int is_eq = ((ct2_zero_bits & bit) != 0) && (icr[k] == (tq ? 4 : 3));
                    if (is_eq) {
                        nz_a[k] = 0.0;
                        if (mirror_eq) rdz[k] = fabs(rdz[k]);
                    }
                    const int c = icr[k];
                    if (c == 1) {
                        if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                        else {
                            const double d = 1.0 - margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    } else if (c == 2) {
                        if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                        else {
                            const double d = 1.0 + margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 2; stop_mask |= bit;
                        }
                    } else if (c == 3) {
                        if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    } else if (c == 4) {
                        if (is_eq && mirror_eq) { /* stay */ }
                        else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    } else if (c == 5) {
                        if (iz_a[k] > 1) { iz_a[k] -= 1; ic_a[k] -= nxy; }
                        else if (cyclic_phi) { iz_a[k] = nz; ic_a[k] += (nz - 1) * nxy; }
                        else {
                            const double ox = nx_a[k], oy = ny_a[k];
                            nx_a[k] = ox + margin_small * oy; ny_a[k] = oy - margin_small * ox;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    } else {
                        if (iz_a[k] < nz) { iz_a[k] += 1; ic_a[k] += nxy; }
                        else if (cyclic_phi) { iz_a[k] = 1; ic_a[k] -= (nz - 1) * nxy; }
                        else {
                            const double ox = nx_a[k], oy = ny_a[k];
                            nx_a[k] = ox - margin_small * oy; ny_a[k] = oy + margin_small * ox;
                            ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    }
                    if (dead_bits & bit) status_out[k] = 2;
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(ener, vener);
    if (scat_mode == 5) {
        _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
        _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
    }
    _mm256_storeu_pd(tau, vtau);
    ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
    iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
    iz[0] = iz0; iz[1] = iz1; iz[2] = iz2; iz[3] = iz3;
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)nx; (void)ny; (void)nz; (void)nspec; (void)scat_mode; (void)mirror_eq; (void)cyclic_phi;
    (void)rsq; (void)th; (void)ph; (void)topq; (void)dustdens; (void)cell_cache;
    (void)pu1_in; (void)pu2_in; (void)tbuf; (void)rx; (void)ry; (void)rz;
    (void)rdx; (void)rdy; (void)rdz; (void)dxy2; (void)dz2; (void)ener; (void)ener_lim;
    (void)pe; (void)pq; (void)pu; (void)pv; (void)tau; (void)taupath;
    (void)icell; (void)ix; (void)iy; (void)iz;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


int radmc_mc_scat4_spher2d_avx2(
    int nx, int ny, int nspec, int scat_mode, int mirror_eq,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    const double * __restrict dustdens,
    const double * __restrict cell_cache,
    const double * __restrict pu1_in,
    const double * __restrict pu2_in,
    double * __restrict tbuf,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    double * __restrict ener, const double * __restrict ener_lim,
    double * __restrict pe, double * __restrict pq, double * __restrict pu, double * __restrict pv,
    double * __restrict tau, const double * __restrict taupath,
    int * __restrict icell, int * __restrict ix, int * __restrict iy,
    int * __restrict status_out)
{
    const double margin_small = 5.0e-12;
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d vtwo  = _mm256_set1_pd(2.0);
    const __m256d v1e50 = _mm256_set1_pd(1.0e50);

    __m256d vx       = _mm256_loadu_pd(rx);
    __m256d vy       = _mm256_loadu_pd(ry);
    __m256d vz       = _mm256_loadu_pd(rz);
    const __m256d vdx   = _mm256_loadu_pd(rdx);
    const __m256d vdy   = _mm256_loadu_pd(rdy);
    __m256d vdz         = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    __m256d vener       = _mm256_loadu_pd(ener);
    const __m256d vener_lim = _mm256_loadu_pd(ener_lim);
    __m256d vpe = (scat_mode == 5) ? _mm256_loadu_pd(pe) : vzero;
    __m256d vpq = (scat_mode == 5) ? _mm256_loadu_pd(pq) : vzero;
    __m256d vpu = (scat_mode == 5) ? _mm256_loadu_pd(pu) : vzero;
    __m256d vpv = (scat_mode == 5) ? _mm256_loadu_pd(pv) : vzero;
    __m256d vtau        = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);

    __m256d vpu1[4], vpu2[4];
    if (scat_mode >= 4) {
        for (int k = 0; k < 4; ++k) {
            vpu1[k] = _mm256_loadu_pd(pu1_in + k * 4);
            vpu2[k] = (nspec == 2) ? _mm256_loadu_pd(pu2_in + k * 4) : vzero;
        }
    }

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];
    int ix0 = ix[0], ix1 = ix[1], ix2 = ix[2], ix3 = ix[3];
    int iy0 = iy[0], iy1 = iy[1], iy2 = iy[2], iy3 = iy[3];

    for (int step = 0; step < 100000; ++step) {
        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4] = {
            (hit_in_bits & 1) ? 1 : 2, (hit_in_bits & 2) ? 1 : 2,
            (hit_in_bits & 4) ? 1 : 2, (hit_in_bits & 8) ? 1 : 2
        };

        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);
        const int tq_arr[4] = { topq[iy0 - 1], topq[iy1 - 1], topq[iy2 - 1], topq[iy3 - 1] };

        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits  = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq   = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
            }
        }
        {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));
            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                }
            }
        }
        if (ct2_zero_bits != 15) {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));
            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                }
            }
        }

        const size_t c0 = (size_t)(ic0 - 1) * 3, c1 = (size_t)(ic1 - 1) * 3;
        const size_t c2 = (size_t)(ic2 - 1) * 3, c3 = (size_t)(ic3 - 1) * 3;
        const __m256d vaa   = _mm256_set_pd(cell_cache[c3],     cell_cache[c2],     cell_cache[c1],     cell_cache[c0]);
        const __m256d vas   = _mm256_set_pd(cell_cache[c3 + 1], cell_cache[c2 + 1], cell_cache[c1 + 1], cell_cache[c0 + 1]);
        const __m256d vinvv = _mm256_set_pd(cell_cache[c3 + 2], cell_cache[c2 + 2], cell_cache[c1 + 2], cell_cache[c0 + 2]);

        const __m256d vdtau     = _mm256_mul_pd(vas, vcross_ds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const __m256d m_ev      = _mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ);
        const int ev_mask       = _mm256_movemask_pd(m_ev);
        const int ic_a_cur[4]   = { ic0, ic1, ic2, ic3 };

        if (ev_mask == 0) {
            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vcross_ds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vcross_ds, vdtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx = _mm256_fmadd_pd(vcross_ds, vdx, vx);
            const __m256d vny = _mm256_fmadd_pd(vcross_ds, vdy, vy);
            const __m256d vnz = _mm256_fmadd_pd(vcross_ds, vdz, vz);
            vtau = vtau_next;

            double nx_a[4], ny_a[4], nz_a[4];
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = dead_bits, dz_changed = 0, pos_changed = 0;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                const int tq = tq_arr[k];
                if (tq) { if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
                else    { if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
                const int is_eq = ((ct2_zero_bits & bit) != 0) && (icr[k] == (tq ? 4 : 3));
                if (is_eq) {
                    nz_a[k] = 0.0; pos_changed = 1;
                    if (mirror_eq) { rdz[k] = fabs(rdz[k]); dz_changed = 1; }
                }
                const int c = icr[k];
                if (c == 1) {
                    if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                    else {
                        const double d = 1.0 - margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                } else if (c == 2) {
                    if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                    else {
                        const double d = 1.0 + margin_small;
                        nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 2; stop_mask |= bit;
                    }
                } else if (c == 3) {
                    if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                    else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                } else {
                    if (is_eq && mirror_eq) { /* stay */ }
                    else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                    else {
                        const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                        const double d = margin_small * nz_a[k] / rc;
                        nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc;
                        ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                        status_out[k] = 3; stop_mask |= bit;
                    }
                }
                if (dead_bits & bit) status_out[k] = 2;
            }

            if (stop_mask != 0) {
                for (int k = 0; k < 4; ++k) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k];
                }
                _mm256_storeu_pd(ener, vener);
                if (scat_mode == 5) {
                    _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                    _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
                }
                _mm256_storeu_pd(tau, vtau);
                return stop_mask;
            }
            if (pos_changed) {
                vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a);
            } else {
                vx = vnx; vy = vny; vz = vnz;
            }
            if (dz_changed) vdz = _mm256_loadu_pd(rdz);
            ix0 = ix_a[0]; ix1 = ix_a[1]; ix2 = ix_a[2]; ix3 = ix_a[3];
            iy0 = iy_a[0]; iy1 = iy_a[1]; iy2 = iy_a[2]; iy3 = iy_a[3];
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            const __m256d vdt_ev  = _mm256_sub_pd(vtaupath, vtau);
            const __m256d vds_ev  = _mm256_div_pd(vdt_ev, _mm256_max_pd(vas, _mm256_set1_pd(1.0e-300)));
            const __m256d vstep_ds   = _mm256_blendv_pd(vcross_ds, vds_ev, m_ev);
            const __m256d vstep_dtau = _mm256_blendv_pd(vdtau, vdt_ev, m_ev);

            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vstep_ds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vstep_ds, vstep_dtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx = _mm256_fmadd_pd(vstep_ds, vdx, vx);
            const __m256d vny = _mm256_fmadd_pd(vstep_ds, vdy, vy);
            const __m256d vnz = _mm256_fmadd_pd(vstep_ds, vdz, vz);

            double nx_a[4], ny_a[4], nz_a[4], tau_n[4];
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            _mm256_storeu_pd(tau_n, vtau_next);
            _mm256_storeu_pd(ener, vener);
            if (scat_mode == 5) {
                _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
            }

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = ev_mask | dead_bits;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (ev_mask & bit) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k];
                    tau[k] = 0.0;
                    status_out[k] = (dead_bits & bit) ? 2 : 1;
                } else {
                    tau[k] = tau_n[k];
                    const int tq = tq_arr[k];
                    if (tq) { if (nz_a[k] < 0.0) nz_a[k] = 0.0; }
                    else    { if (nz_a[k] > 0.0) nz_a[k] = 0.0; }
                    const int is_eq = ((ct2_zero_bits & bit) != 0) && (icr[k] == (tq ? 4 : 3));
                    if (is_eq) {
                        nz_a[k] = 0.0;
                        if (mirror_eq) rdz[k] = fabs(rdz[k]);
                    }
                    const int c = icr[k];
                    if (c == 1) {
                        if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                        else {
                            const double d = 1.0 - margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    } else if (c == 2) {
                        if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                        else {
                            const double d = 1.0 + margin_small;
                            nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 2; stop_mask |= bit;
                        }
                    } else if (c == 3) {
                        if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    } else {
                        if (is_eq && mirror_eq) { /* stay */ }
                        else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                        else {
                            const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                            const double d = margin_small * nz_a[k] / rc;
                            nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc;
                            ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                            status_out[k] = 3; stop_mask |= bit;
                        }
                    }
                    if (dead_bits & bit) status_out[k] = 2;
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(ener, vener);
    if (scat_mode == 5) {
        _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
        _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
    }
    _mm256_storeu_pd(tau, vtau);
    ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
    iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)nx; (void)ny; (void)nspec; (void)scat_mode; (void)mirror_eq;
    (void)rsq; (void)th; (void)topq; (void)dustdens; (void)cell_cache;
    (void)pu1_in; (void)pu2_in; (void)tbuf; (void)rx; (void)ry; (void)rz;
    (void)rdx; (void)rdy; (void)rdz; (void)dxy2; (void)dz2; (void)ener; (void)ener_lim;
    (void)pe; (void)pq; (void)pu; (void)pv; (void)tau; (void)taupath;
    (void)icell; (void)ix; (void)iy;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


int radmc_mc_scat4_cart_reg_avx2(
    int nx, int ny, int nz, int nspec, int scat_mode,
    const double * __restrict xi_x,
    const double * __restrict xi_y,
    const double * __restrict xi_z,
    const double * __restrict dustdens,
    const double * __restrict cell_cache,
    const double * __restrict pu1_in,
    const double * __restrict pu2_in,
    double * __restrict tbuf,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    double * __restrict ener, const double * __restrict ener_lim,
    double * __restrict pe, double * __restrict pq, double * __restrict pu, double * __restrict pv,
    double * __restrict tau, const double * __restrict taupath,
    int * __restrict icell, int * __restrict ix, int * __restrict iy, int * __restrict iz,
    int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d v1e99 = _mm256_set1_pd(1.0e99);
    const int nxy = nx * ny;

    __m256d vx = _mm256_loadu_pd(rx);
    __m256d vy = _mm256_loadu_pd(ry);
    __m256d vz = _mm256_loadu_pd(rz);
    const __m256d vdx    = _mm256_loadu_pd(rdx);
    const __m256d vdy    = _mm256_loadu_pd(rdy);
    const __m256d vdz    = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    __m256d vener        = _mm256_loadu_pd(ener);
    const __m256d vener_lim = _mm256_loadu_pd(ener_lim);
    __m256d vpe = (scat_mode == 5) ? _mm256_loadu_pd(pe) : vzero;
    __m256d vpq = (scat_mode == 5) ? _mm256_loadu_pd(pq) : vzero;
    __m256d vpu = (scat_mode == 5) ? _mm256_loadu_pd(pu) : vzero;
    __m256d vpv = (scat_mode == 5) ? _mm256_loadu_pd(pv) : vzero;
    __m256d vtau         = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);

    __m256d vpu1[4], vpu2[4];
    if (scat_mode >= 4) {
        for (int k = 0; k < 4; ++k) {
            vpu1[k] = _mm256_loadu_pd(pu1_in + k * 4);
            vpu2[k] = (nspec == 2) ? _mm256_loadu_pd(pu2_in + k * 4) : vzero;
        }
    }

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];
    int ix0 = ix[0], ix1 = ix[1], ix2 = ix[2], ix3 = ix[3];
    int iy0 = iy[0], iy1 = iy[1], iy2 = iy[2], iy3 = iy[3];
    int iz0 = iz[0], iz1 = iz[1], iz2 = iz[2], iz3 = iz[3];

    for (int step = 0; step < 100000; ++step) {
        const __m256d vx1 = _mm256_set_pd(xi_x[ix3 - 1], xi_x[ix2 - 1], xi_x[ix1 - 1], xi_x[ix0 - 1]);
        const __m256d vx2 = _mm256_set_pd(xi_x[ix3],     xi_x[ix2],     xi_x[ix1],     xi_x[ix0]);
        const __m256d vy1 = _mm256_set_pd(xi_y[iy3 - 1], xi_y[iy2 - 1], xi_y[iy1 - 1], xi_y[iy0 - 1]);
        const __m256d vy2 = _mm256_set_pd(xi_y[iy3],     xi_y[iy2],     xi_y[iy1],     xi_y[iy0]);
        const __m256d vz1 = _mm256_set_pd(xi_z[iz3 - 1], xi_z[iz2 - 1], xi_z[iz1 - 1], xi_z[iz0 - 1]);
        const __m256d vz2 = _mm256_set_pd(xi_z[iz3],     xi_z[iz2],     xi_z[iz1],     xi_z[iz0]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ)));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(ener, vener);
            if (scat_mode == 5) {
                _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
            }
            _mm256_storeu_pd(tau, vtau);
            ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
            iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
            iz[0] = iz0; iz[1] = iz1; iz[2] = iz2; iz[3] = iz3;
            icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
            for (int k = 0; k < 4; ++k) if (tie_bits & (1 << k)) status_out[k] = 4;
            return tie_bits;
        }

        const __m256d m_x_lt_y  = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy     = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        const __m256d vds       = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x   = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y   = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        const size_t c0 = (size_t)(ic0 - 1) * 3, c1 = (size_t)(ic1 - 1) * 3;
        const size_t c2 = (size_t)(ic2 - 1) * 3, c3 = (size_t)(ic3 - 1) * 3;
        const __m256d vaa   = _mm256_set_pd(cell_cache[c3],     cell_cache[c2],     cell_cache[c1],     cell_cache[c0]);
        const __m256d vas   = _mm256_set_pd(cell_cache[c3 + 1], cell_cache[c2 + 1], cell_cache[c1 + 1], cell_cache[c0 + 1]);
        const __m256d vinvv = _mm256_set_pd(cell_cache[c3 + 2], cell_cache[c2 + 2], cell_cache[c1 + 2], cell_cache[c0 + 2]);

        const __m256d vdtau     = _mm256_mul_pd(vas, vds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const __m256d m_ev      = _mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ);
        const int ev_mask       = _mm256_movemask_pd(m_ev);
        const int dirx_bits     = _mm256_movemask_pd(m_dir_x);
        const int diry_bits     = _mm256_movemask_pd(m_dir_y);
        const int ic_a_cur[4]   = { ic0, ic1, ic2, ic3 };

        if (ev_mask == 0) {
            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vds, vdtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            vx = _mm256_blendv_pd(_mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
            vy = _mm256_blendv_pd(_mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
            vz = _mm256_blendv_pd(vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
            vtau = vtau_next;

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = dead_bits;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (dirx_bits & bit) {
                    if (dx_pos_bits & bit) {
                        if (++ix_a[k] > nx) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] += 1;
                    } else {
                        if (--ix_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] -= 1;
                    }
                } else if (diry_bits & bit) {
                    if (dy_pos_bits & bit) {
                        if (++iy_a[k] > ny) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] += nx;
                    } else {
                        if (--iy_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] -= nx;
                    }
                } else {
                    if (dz_pos_bits & bit) {
                        if (++iz_a[k] > nz) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] += nxy;
                    } else {
                        if (--iz_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                        else ic_a[k] -= nxy;
                    }
                }
                if (dead_bits & bit) status_out[k] = 2;
            }

            if (stop_mask != 0) {
                _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
                _mm256_storeu_pd(ener, vener);
                if (scat_mode == 5) {
                    _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                    _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
                }
                _mm256_storeu_pd(tau, vtau);
                for (int k = 0; k < 4; ++k) {
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
                return stop_mask;
            }
            ix0 = ix_a[0]; ix1 = ix_a[1]; ix2 = ix_a[2]; ix3 = ix_a[3];
            iy0 = iy_a[0]; iy1 = iy_a[1]; iy2 = iy_a[2]; iy3 = iy_a[3];
            iz0 = iz_a[0]; iz1 = iz_a[1]; iz2 = iz_a[2]; iz3 = iz_a[3];
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            const __m256d vdt_ev  = _mm256_sub_pd(vtaupath, vtau);
            const __m256d vds_ev  = _mm256_div_pd(vdt_ev, _mm256_max_pd(vas, _mm256_set1_pd(1.0e-300)));
            const __m256d vstep_ds   = _mm256_blendv_pd(vds, vds_ev, m_ev);
            const __m256d vstep_dtau = _mm256_blendv_pd(vdtau, vdt_ev, m_ev);

            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vstep_ds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vstep_ds, vstep_dtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx_c = _mm256_blendv_pd(_mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
            const __m256d vny_c = _mm256_blendv_pd(_mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
            const __m256d vnz_c = _mm256_blendv_pd(vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
            const __m256d vnx = _mm256_blendv_pd(vnx_c, _mm256_fmadd_pd(vds_ev, vdx, vx), m_ev);
            const __m256d vny = _mm256_blendv_pd(vny_c, _mm256_fmadd_pd(vds_ev, vdy, vy), m_ev);
            const __m256d vnz = _mm256_blendv_pd(vnz_c, _mm256_fmadd_pd(vds_ev, vdz, vz), m_ev);

            _mm256_storeu_pd(rx, vnx); _mm256_storeu_pd(ry, vny); _mm256_storeu_pd(rz, vnz);
            _mm256_storeu_pd(ener, vener);
            if (scat_mode == 5) {
                _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
            }
            double tau_n[4];
            _mm256_storeu_pd(tau_n, vtau_next);

            int ix_a[4] = { ix0, ix1, ix2, ix3 };
            int iy_a[4] = { iy0, iy1, iy2, iy3 };
            int iz_a[4] = { iz0, iz1, iz2, iz3 };
            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = ev_mask | dead_bits;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (ev_mask & bit) {
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                    tau[k] = 0.0;
                    status_out[k] = (dead_bits & bit) ? 2 : 1;
                } else {
                    tau[k] = tau_n[k];
                    if (dirx_bits & bit) {
                        if (dx_pos_bits & bit) {
                            if (++ix_a[k] > nx) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] += 1;
                        } else {
                            if (--ix_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] -= 1;
                        }
                    } else if (diry_bits & bit) {
                        if (dy_pos_bits & bit) {
                            if (++iy_a[k] > ny) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] += nx;
                        } else {
                            if (--iy_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] -= nx;
                        }
                    } else {
                        if (dz_pos_bits & bit) {
                            if (++iz_a[k] > nz) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] += nxy;
                        } else {
                            if (--iz_a[k] < 1) { ic_a[k] = 0; ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; status_out[k] = 2; stop_mask |= bit; }
                            else ic_a[k] -= nxy;
                        }
                    }
                    if (dead_bits & bit) status_out[k] = 2;
                    ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(ener, vener);
    if (scat_mode == 5) {
        _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
        _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
    }
    _mm256_storeu_pd(tau, vtau);
    ix[0] = ix0; ix[1] = ix1; ix[2] = ix2; ix[3] = ix3;
    iy[0] = iy0; iy[1] = iy1; iy[2] = iy2; iy[3] = iy3;
    iz[0] = iz0; iz[1] = iz1; iz[2] = iz2; iz[3] = iz3;
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)nx; (void)ny; (void)nz; (void)nspec; (void)scat_mode;
    (void)xi_x; (void)xi_y; (void)xi_z; (void)dustdens; (void)cell_cache;
    (void)pu1_in; (void)pu2_in; (void)tbuf; (void)rx; (void)ry; (void)rz;
    (void)rdx; (void)rdy; (void)rdz; (void)invdx; (void)invdy; (void)invdz;
    (void)ener; (void)ener_lim; (void)pe; (void)pq; (void)pu; (void)pv;
    (void)tau; (void)taupath; (void)icell; (void)ix; (void)iy; (void)iz;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


int radmc_mc_scat4_cart_amr_avx2(
    int xdim, int ydim, int zdim, int nspec, int scat_mode,
    const double * __restrict leaf_bounds,
    const int * __restrict leaf_info,
    const double * __restrict node_xc,
    const int * __restrict node_child,
    const double * __restrict dustdens,
    const double * __restrict cell_cache,
    const double * __restrict pu1_in,
    const double * __restrict pu2_in,
    double * __restrict tbuf,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    double * __restrict ener, const double * __restrict ener_lim,
    double * __restrict pe, double * __restrict pq, double * __restrict pu, double * __restrict pv,
    double * __restrict tau, const double * __restrict taupath,
    int * __restrict icell, int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero = _mm256_setzero_pd();
    const __m256d v1e99 = _mm256_set1_pd(1.0e99);

    __m256d vx = _mm256_loadu_pd(rx);
    __m256d vy = _mm256_loadu_pd(ry);
    __m256d vz = _mm256_loadu_pd(rz);
    const __m256d vdx    = _mm256_loadu_pd(rdx);
    const __m256d vdy    = _mm256_loadu_pd(rdy);
    const __m256d vdz    = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    __m256d vener        = _mm256_loadu_pd(ener);
    const __m256d vener_lim = _mm256_loadu_pd(ener_lim);
    __m256d vpe = (scat_mode == 5) ? _mm256_loadu_pd(pe) : vzero;
    __m256d vpq = (scat_mode == 5) ? _mm256_loadu_pd(pq) : vzero;
    __m256d vpu = (scat_mode == 5) ? _mm256_loadu_pd(pu) : vzero;
    __m256d vpv = (scat_mode == 5) ? _mm256_loadu_pd(pv) : vzero;
    __m256d vtau         = _mm256_loadu_pd(tau);
    const __m256d vtaupath = _mm256_loadu_pd(taupath);

    __m256d vpu1[4], vpu2[4];
    if (scat_mode >= 4) {
        for (int k = 0; k < 4; ++k) {
            vpu1[k] = _mm256_loadu_pd(pu1_in + k * 4);
            vpu2[k] = (nspec == 2) ? _mm256_loadu_pd(pu2_in + k * 4) : vzero;
        }
    }

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ic0 = icell[0], ic1 = icell[1], ic2 = icell[2], ic3 = icell[3];

    for (int step = 0; step < 100000; ++step) {
        const double *b0 = leaf_bounds + (size_t)(ic0 - 1) * 6;
        const double *b1 = leaf_bounds + (size_t)(ic1 - 1) * 6;
        const double *b2 = leaf_bounds + (size_t)(ic2 - 1) * 6;
        const double *b3 = leaf_bounds + (size_t)(ic3 - 1) * 6;

        const __m256d vx1 = _mm256_set_pd(b3[0], b2[0], b1[0], b0[0]);
        const __m256d vx2 = _mm256_set_pd(b3[1], b2[1], b1[1], b0[1]);
        const __m256d vy1 = _mm256_set_pd(b3[2], b2[2], b1[2], b0[2]);
        const __m256d vy2 = _mm256_set_pd(b3[3], b2[3], b1[3], b0[3]);
        const __m256d vz1 = _mm256_set_pd(b3[4], b2[4], b1[4], b0[4]);
        const __m256d vz2 = _mm256_set_pd(b3[5], b2[5], b1[5], b0[5]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ)));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(ener, vener);
            if (scat_mode == 5) {
                _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
            }
            _mm256_storeu_pd(tau, vtau);
            icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
            for (int k = 0; k < 4; ++k) if (tie_bits & (1 << k)) status_out[k] = 4;
            return tie_bits;
        }

        const __m256d m_x_lt_y  = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy     = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        const __m256d vds       = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x   = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y   = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        const size_t c0 = (size_t)(ic0 - 1) * 3, c1 = (size_t)(ic1 - 1) * 3;
        const size_t c2 = (size_t)(ic2 - 1) * 3, c3 = (size_t)(ic3 - 1) * 3;
        const __m256d vaa   = _mm256_set_pd(cell_cache[c3],     cell_cache[c2],     cell_cache[c1],     cell_cache[c0]);
        const __m256d vas   = _mm256_set_pd(cell_cache[c3 + 1], cell_cache[c2 + 1], cell_cache[c1 + 1], cell_cache[c0 + 1]);
        const __m256d vinvv = _mm256_set_pd(cell_cache[c3 + 2], cell_cache[c2 + 2], cell_cache[c1 + 2], cell_cache[c0 + 2]);

        const __m256d vdtau     = _mm256_mul_pd(vas, vds);
        const __m256d vtau_next = _mm256_add_pd(vtau, vdtau);
        const __m256d m_ev      = _mm256_cmp_pd(vtau_next, vtaupath, _CMP_GE_OQ);
        const int ev_mask       = _mm256_movemask_pd(m_ev);
        const int dirx_bits     = _mm256_movemask_pd(m_dir_x);
        const int diry_bits     = _mm256_movemask_pd(m_dir_y);
        const int ic_a_cur[4]   = { ic0, ic1, ic2, ic3 };

        if (ev_mask == 0) {
            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vds, vdtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx = _mm256_blendv_pd(_mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
            const __m256d vny = _mm256_blendv_pd(_mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
            const __m256d vnz = _mm256_blendv_pd(vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
            vtau = vtau_next;

            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            double nx_a[4], ny_a[4], nz_a[4];
            int unpacked = 0, pos_nudged = 0, stop_mask = dead_bits;

            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                const int *info = leaf_info + (size_t)(ic_a[k] - 1) * 10;
                int idir, ilr, nxt;
                if (dirx_bits & bit) {
                    idir = 1;
                    if (dx_pos_bits & bit) { ilr = 1; nxt = info[5]; } else { ilr = 2; nxt = info[4]; }
                } else if (diry_bits & bit) {
                    idir = 2;
                    if (dy_pos_bits & bit) { ilr = 1; nxt = info[7]; } else { ilr = 2; nxt = info[6]; }
                } else {
                    idir = 3;
                    if (dz_pos_bits & bit) { ilr = 1; nxt = info[9]; } else { ilr = 2; nxt = info[8]; }
                }
                if (nxt > 0) {
                    ic_a[k] = nxt;
                } else if (nxt == 0) {
                    ic_a[k] = 0; status_out[k] = 2; stop_mask |= bit;
                } else {
                    if (!unpacked) {
                        _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
                        unpacked = 1;
                    }
                    double xk = nx_a[k], yk = ny_a[k], zk = nz_a[k];
                    ic_a[k] = amr_descend_flat(-nxt, idir, ilr, xdim, ydim, zdim, node_xc, node_child, &xk, &yk, &zk);
                    if (xk != nx_a[k] || yk != ny_a[k] || zk != nz_a[k]) {
                        nx_a[k] = xk; ny_a[k] = yk; nz_a[k] = zk; pos_nudged = 1;
                    }
                }
                if (dead_bits & bit) status_out[k] = 2;
            }

            if (stop_mask != 0) {
                if (!unpacked) { _mm256_storeu_pd(rx, vnx); _mm256_storeu_pd(ry, vny); _mm256_storeu_pd(rz, vnz); }
                else { for (int k = 0; k < 4; ++k) { rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k]; } }
                _mm256_storeu_pd(ener, vener);
                if (scat_mode == 5) {
                    _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                    _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
                }
                _mm256_storeu_pd(tau, vtau);
                for (int k = 0; k < 4; ++k) icell[k] = ic_a[k];
                return stop_mask;
            }
            if (pos_nudged) { vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a); }
            else            { vx = vnx; vy = vny; vz = vnz; }
            ic0 = ic_a[0]; ic1 = ic_a[1]; ic2 = ic_a[2]; ic3 = ic_a[3];
        } else {
            const __m256d vdt_ev  = _mm256_sub_pd(vtaupath, vtau);
            const __m256d vds_ev  = _mm256_div_pd(vdt_ev, _mm256_max_pd(vas, _mm256_set1_pd(1.0e-300)));
            const __m256d vstep_ds   = _mm256_blendv_pd(vds, vds_ev, m_ev);
            const __m256d vstep_dtau = _mm256_blendv_pd(vdtau, vdt_ev, m_ev);

            __m256d vxpt, vxxt;
            scat4_compute_attenuation(_mm256_mul_pd(vaa, vstep_ds), &vxpt, &vxxt);
            scat4_deposit_tbuf(scat_mode, nspec, ic_a_cur, vstep_ds, vstep_dtau, vinvv,
                               vener, vpe, vxxt, dustdens, vpu1, vpu2, tbuf);
            vener = _mm256_mul_pd(vener, vxpt);
            if (scat_mode == 5) {
                vpe = _mm256_mul_pd(vpe, vxpt); vpq = _mm256_mul_pd(vpq, vxpt);
                vpu = _mm256_mul_pd(vpu, vxpt); vpv = _mm256_mul_pd(vpv, vxpt);
            }
            const int dead_bits = _mm256_movemask_pd(_mm256_cmp_pd(vener, vener_lim, _CMP_LE_OQ));

            const __m256d vnx_c = _mm256_blendv_pd(_mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
            const __m256d vny_c = _mm256_blendv_pd(_mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
            const __m256d vnz_c = _mm256_blendv_pd(vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
            const __m256d vnx = _mm256_blendv_pd(vnx_c, _mm256_fmadd_pd(vds_ev, vdx, vx), m_ev);
            const __m256d vny = _mm256_blendv_pd(vny_c, _mm256_fmadd_pd(vds_ev, vdy, vy), m_ev);
            const __m256d vnz = _mm256_blendv_pd(vnz_c, _mm256_fmadd_pd(vds_ev, vdz, vz), m_ev);

            double nx_a[4], ny_a[4], nz_a[4], tau_n[4];
            _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
            _mm256_storeu_pd(tau_n, vtau_next);
            _mm256_storeu_pd(ener, vener);
            if (scat_mode == 5) {
                _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
                _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
            }

            int ic_a[4] = { ic0, ic1, ic2, ic3 };
            int stop_mask = ev_mask | dead_bits;
            for (int k = 0; k < 4; ++k) {
                const int bit = 1 << k;
                if (ev_mask & bit) {
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    icell[k] = ic_a[k];
                    tau[k] = 0.0;
                    status_out[k] = (dead_bits & bit) ? 2 : 1;
                } else {
                    tau[k] = tau_n[k];
                    const int *info = leaf_info + (size_t)(ic_a[k] - 1) * 10;
                    int idir, ilr, nxt;
                    if (dirx_bits & bit) {
                        idir = 1;
                        if (dx_pos_bits & bit) { ilr = 1; nxt = info[5]; } else { ilr = 2; nxt = info[4]; }
                    } else if (diry_bits & bit) {
                        idir = 2;
                        if (dy_pos_bits & bit) { ilr = 1; nxt = info[7]; } else { ilr = 2; nxt = info[6]; }
                    } else {
                        idir = 3;
                        if (dz_pos_bits & bit) { ilr = 1; nxt = info[9]; } else { ilr = 2; nxt = info[8]; }
                    }
                    if (nxt > 0) ic_a[k] = nxt;
                    else if (nxt == 0) { ic_a[k] = 0; status_out[k] = 2; stop_mask |= bit; }
                    else ic_a[k] = amr_descend_flat(-nxt, idir, ilr, xdim, ydim, zdim, node_xc, node_child,
                                                    &nx_a[k], &ny_a[k], &nz_a[k]);
                    if (dead_bits & bit) status_out[k] = 2;
                    rx[k] = nx_a[k]; ry[k] = ny_a[k]; rz[k] = nz_a[k];
                    icell[k] = ic_a[k];
                }
            }
            return stop_mask;
        }
    }
    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(ener, vener);
    if (scat_mode == 5) {
        _mm256_storeu_pd(pe, vpe); _mm256_storeu_pd(pq, vpq);
        _mm256_storeu_pd(pu, vpu); _mm256_storeu_pd(pv, vpv);
    }
    _mm256_storeu_pd(tau, vtau);
    icell[0] = ic0; icell[1] = ic1; icell[2] = ic2; icell[3] = ic3;
    return 0;
#else
    (void)xdim; (void)ydim; (void)zdim; (void)nspec; (void)scat_mode;
    (void)leaf_bounds; (void)leaf_info; (void)node_xc; (void)node_child;
    (void)dustdens; (void)cell_cache; (void)pu1_in; (void)pu2_in; (void)tbuf;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)invdx; (void)invdy; (void)invdz; (void)ener; (void)ener_lim;
    (void)pe; (void)pq; (void)pu; (void)pv; (void)tau; (void)taupath; (void)icell;
    status_out[0] = 4; status_out[1] = 4; status_out[2] = 4; status_out[3] = 4;
    return 15;
#endif
}


/* ============================================================================
 * 4-ray AVX2 cached 1st-order & tausurf camera walker for 3D regular spherical
 * grids (Step 3B: cam4_mode = 4, supports mode=0 scalar, mode=1 tausurf,
 *  mode=2 full 4-Stokes).
 * ============================================================================ */
int radmc_cam_trace4_spher3d_avx2(
    int nx, int ny, int nz, int mirror_eq, int cyclic_phi,
    int active_mask, int mode, int do_celldxmin,
    double refine_thresh, double refine_crit, double rin2, double cav_dx,
    const double * __restrict rsq,
    const double * __restrict th,
    const double * __restrict ph,
    const int * __restrict topq,
    const double * __restrict sph_rc,
    const double * __restrict sph_dumr,
    const double * __restrict sph_tht,
    const double * __restrict sph_thp,
    const double * __restrict alp,
    const double * __restrict src,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    double * __restrict dsend,
    double * __restrict intens,
    double * __restrict celldxmin,
    double * __restrict taustop,
    double * __restrict xstop, double * __restrict ystop, double * __restrict zstop,
    int * __restrict ix, int * __restrict iy, int * __restrict iz, int * __restrict icell,
    int * __restrict status_out)
{
    const double margin_small = 5.0e-12;
    const double small_val    = 1.0e-12;
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vone   = _mm256_set1_pd(1.0);
    const __m256d vtwo   = _mm256_set1_pd(2.0);
    const __m256d v1e50  = _mm256_set1_pd(1.0e50);
    const __m256d vsmall = _mm256_set1_pd(small_val);
    const __m256d vnsm   = _mm256_set1_pd(-small_val);
    const __m256d vabsm  = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7fffffffffffffffLL));
    const __m256d vthr   = _mm256_set1_pd(refine_thresh);
    const __m256d vcrit  = _mm256_set1_pd(refine_crit);
    const int nxy        = nx * ny;

    int amask = active_mask & 15;
    if (amask == 0) return 0;

    __m256d m_act  = mask4_from_bits(amask);
    __m256d vx     = _mm256_loadu_pd(rx);
    __m256d vy     = _mm256_loadu_pd(ry);
    __m256d vz     = _mm256_loadu_pd(rz);
    const __m256d vdx   = _mm256_loadu_pd(rdx);
    const __m256d vdy   = _mm256_loadu_pd(rdy);
    __m256d vdz         = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    __m256d vdsend = _mm256_loadu_pd(dsend);
    __m256d vint   = (mode != 2) ? _mm256_loadu_pd(intens) : vzero;
    __m256d vst0   = (mode == 2) ? _mm256_loadu_pd(intens +  0) : vzero;
    __m256d vst1   = (mode == 2) ? _mm256_loadu_pd(intens +  4) : vzero;
    __m256d vst2   = (mode == 2) ? _mm256_loadu_pd(intens +  8) : vzero;
    __m256d vst3   = (mode == 2) ? _mm256_loadu_pd(intens + 12) : vzero;
    __m256d vcdx   = do_celldxmin ? _mm256_loadu_pd(celldxmin) : _mm256_set1_pd(1.0e99);
    __m256d vtstop = (mode == 1) ? _mm256_loadu_pd(taustop) : _mm256_set1_pd(1.0e91);
    const __m256d vaz   = _mm256_and_pd(vdz, vabsm);
    const __m256d v1maz = _mm256_sub_pd(vone, vaz);

    int ix_a[4] = { ix[0], ix[1], ix[2], ix[3] };
    int iy_a[4] = { iy[0], iy[1], iy[2], iy[3] };
    int iz_a[4] = { iz[0], iz[1], iz[2], iz[3] };
    int ic_a[4] = { icell[0], icell[1], icell[2], icell[3] };

    for (int step = 0; step < 100000; ++step) {
        const int ix0 = (amask & 1) ? ix_a[0] : 1, ix1 = (amask & 2) ? ix_a[1] : 1;
        const int ix2 = (amask & 4) ? ix_a[2] : 1, ix3 = (amask & 8) ? ix_a[3] : 1;
        const int iy0 = (amask & 1) ? iy_a[0] : 1, iy1 = (amask & 2) ? iy_a[1] : 1;
        const int iy2 = (amask & 4) ? iy_a[2] : 1, iy3 = (amask & 8) ? iy_a[3] : 1;
        const int iz0 = (amask & 1) ? iz_a[0] : 1, iz1 = (amask & 2) ? iz_a[1] : 1;
        const int iz2 = (amask & 4) ? iz_a[2] : 1, iz3 = (amask & 8) ? iz_a[3] : 1;
        const int ic0 = (amask & 1) ? ic_a[0] : 1, ic1 = (amask & 2) ? ic_a[1] : 1;
        const int ic2 = (amask & 4) ? ic_a[2] : 1, ic3 = (amask & 8) ? ic_a[3] : 1;

        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        /* Radial spheres */
        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4] = {
            (hit_in_bits & 1) ? 1 : 2, (hit_in_bits & 2) ? 1 : 2,
            (hit_in_bits & 4) ? 1 : 2, (hit_in_bits & 8) ? 1 : 2
        };

        /* Theta cones */
        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);
        const int tq_arr[4] = { topq[iy0 - 1], topq[iy1 - 1], topq[iy2 - 1], topq[iy3 - 1] };

        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits  = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq   = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
            }
        }
        {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));
            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                }
            }
        }
        if (ct2_zero_bits != 15) {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));
            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                }
            }
        }

        /* Phi planes */
        {
            const __m256d pr0 = _mm256_loadu_pd(ph + (size_t)(iz0 - 1) * 4);
            const __m256d pr1 = _mm256_loadu_pd(ph + (size_t)(iz1 - 1) * 4);
            const __m256d pr2 = _mm256_loadu_pd(ph + (size_t)(iz2 - 1) * 4);
            const __m256d pr3 = _mm256_loadu_pd(ph + (size_t)(iz3 - 1) * 4);
            const __m256d pt0 = _mm256_unpacklo_pd(pr0, pr1);
            const __m256d pt1 = _mm256_unpackhi_pd(pr0, pr1);
            const __m256d pt2 = _mm256_unpacklo_pd(pr2, pr3);
            const __m256d pt3 = _mm256_unpackhi_pd(pr2, pr3);
            const __m256d vsp1 = _mm256_permute2f128_pd(pt0, pt2, 0x20);
            const __m256d vcp1 = _mm256_permute2f128_pd(pt1, pt3, 0x20);
            const __m256d vsp2 = _mm256_permute2f128_pd(pt0, pt2, 0x31);
            const __m256d vcp2 = _mm256_permute2f128_pd(pt1, pt3, 0x31);
            const __m256d m_big = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);

            const __m256d vd2_1 = _mm256_fmsub_pd(vdy, vcp1, _mm256_mul_pd(vdx, vsp1));
            const __m256d vd1_1 = _mm256_fmsub_pd(vx, vsp1, _mm256_mul_pd(vy, vcp1));
            const __m256d m_p1  = _mm256_and_pd(
                _mm256_and_pd(_mm256_cmp_pd(vd2_1, vnsm, _CMP_LT_OQ), _mm256_cmp_pd(vd1_1, vzero, _CMP_LE_OQ)),
                _mm256_or_pd(m_big, _mm256_cmp_pd(vd1_1, _mm256_mul_pd(vcross_ds, vd2_1), _CMP_GT_OQ)));
            if (_mm256_movemask_pd(m_p1)) {
                const __m256d vdsp1 = _mm256_div_pd(vd1_1, _mm256_blendv_pd(vone, vd2_1, m_p1));
                const __m256d m_w1  = _mm256_and_pd(m_p1, _mm256_cmp_pd(vdsp1, vcross_ds, _CMP_LT_OQ));
                const int w1 = _mm256_movemask_pd(m_w1);
                if (w1) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vdsp1, m_w1);
                    for (int k = 0; k < 4; ++k) if (w1 & (1 << k)) icr[k] = 5;
                }
            }

            const __m256d vd2_2 = _mm256_fmsub_pd(vdy, vcp2, _mm256_mul_pd(vdx, vsp2));
            const __m256d vd1_2 = _mm256_fmsub_pd(vx, vsp2, _mm256_mul_pd(vy, vcp2));
            const __m256d m_p2  = _mm256_and_pd(
                _mm256_and_pd(_mm256_cmp_pd(vd2_2, vsmall, _CMP_GT_OQ), _mm256_cmp_pd(vd1_2, vzero, _CMP_GE_OQ)),
                _mm256_or_pd(_mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ),
                             _mm256_cmp_pd(vd1_2, _mm256_mul_pd(vcross_ds, vd2_2), _CMP_LT_OQ)));
            if (_mm256_movemask_pd(m_p2)) {
                const __m256d vdsp2 = _mm256_div_pd(vd1_2, _mm256_blendv_pd(vone, vd2_2, m_p2));
                const __m256d m_w2  = _mm256_and_pd(m_p2, _mm256_cmp_pd(vdsp2, vcross_ds, _CMP_LT_OQ));
                const int w2 = _mm256_movemask_pd(m_w2);
                if (w2) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vdsp2, m_w2);
                    for (int k = 0; k < 4; ++k) if (w2 & (1 << k)) icr[k] = 6;
                }
            }
        }

        const __m256d m_end = _mm256_and_pd(m_act, _mm256_cmp_pd(vcross_ds, vdsend, _CMP_GT_OQ));
        const int end_bits  = _mm256_movemask_pd(m_end);
        if (__builtin_expect(end_bits != 0, 0)) {
            vcross_ds = _mm256_blendv_pd(vcross_ds, vdsend, m_end);
            for (int k = 0; k < 4; ++k) if (end_bits & (1 << k)) icr[k] = 0;
        }

        const __m256d vnx = _mm256_fmadd_pd(vcross_ds, vdx, vx);
        const __m256d vny = _mm256_fmadd_pd(vcross_ds, vdy, vy);
        const __m256d vnz = _mm256_fmadd_pd(vcross_ds, vdz, vz);
        vdsend = _mm256_blendv_pd(vdsend, _mm256_sub_pd(vdsend, vcross_ds), m_act);

        const __m256d valp = _mm256_set_pd(alp[ic3 - 1], alp[ic2 - 1], alp[ic1 - 1], alp[ic0 - 1]);
        if (mode == 0) {
            const __m256d vsrc = _mm256_set_pd(src[ic3 - 1], src[ic2 - 1], src[ic1 - 1], src[ic0 - 1]);
            vint = cam4_rt1st_avx2(vcross_ds, valp, vsrc, vint, m_act);
        } else if (mode == 2) {
            cam4_rt1st_stokes4_avx2(vcross_ds, valp, m_act, amask, ic0, ic1, ic2, ic3, src, &vst0, &vst1, &vst2, &vst3);
        } else {
            const __m256d vdtau    = _mm256_mul_pd(valp, vcross_ds);
            const __m256d vtau_new = _mm256_add_pd(vint, vdtau);
            const __m256d m_hit    = _mm256_and_pd(m_act, _mm256_cmp_pd(vtau_new, vtstop, _CMP_GE_OQ));
            const int hit_bits     = _mm256_movemask_pd(m_hit);
            if (__builtin_expect(hit_bits != 0, 0)) {
                double px_a[4], py_a[4], pz_a[4], nx_t[4], ny_t[4], nz_t[4], in_a[4], dt_a[4];
                _mm256_storeu_pd(px_a, vx); _mm256_storeu_pd(py_a, vy); _mm256_storeu_pd(pz_a, vz);
                _mm256_storeu_pd(nx_t, vnx); _mm256_storeu_pd(ny_t, vny); _mm256_storeu_pd(nz_t, vnz);
                _mm256_storeu_pd(in_a, vint); _mm256_storeu_pd(dt_a, vdtau);
                for (int k = 0; k < 4; ++k) {
                    if (hit_bits & (1 << k)) {
                        double z_end = nz_t[k];
                        const int tq = tq_arr[k];
                        if (icr[k] != 0) {
                            if (tq) { if (z_end < 0.0) z_end = 0.0; }
                            else    { if (z_end > 0.0) z_end = 0.0; }
                            const int is_eq_t = ((ct2_zero_bits & (1 << k)) != 0) && (icr[k] == (tq ? 4 : 3));
                            if (is_eq_t) z_end = 0.0;
                        }
                        if (taustop[k] <= 0.0) {
                            xstop[k] = -1.0e91; ystop[k] = -1.0e91; zstop[k] = -1.0e91;
                        } else {
                            const double epstau = (taustop[k] - in_a[k]) / dt_a[k];
                            xstop[k] = px_a[k] + epstau * (nx_t[k] - px_a[k]);
                            ystop[k] = py_a[k] + epstau * (ny_t[k] - py_a[k]);
                            zstop[k] = pz_a[k] + epstau * (z_end   - pz_a[k]);
                        }
                        taustop[k]    = 1.0e91;
                        status_out[k] = 7;
                        amask &= ~(1 << k);
                    }
                }
                vtstop = _mm256_loadu_pd(taustop);
            }
            vint = _mm256_blendv_pd(vint, vtau_new, m_act);
            if (amask == 0) {
                _mm256_storeu_pd(rx, vnx); _mm256_storeu_pd(ry, vny); _mm256_storeu_pd(rz, vnz);
                _mm256_storeu_pd(dsend, vdsend); _mm256_storeu_pd(intens, vint);
                for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k]; }
                return 0;
            }
        }

        double nx_a[4], ny_a[4], nz_a[4];
        _mm256_storeu_pd(nx_a, vnx); _mm256_storeu_pd(ny_a, vny); _mm256_storeu_pd(nz_a, vnz);
        int vac_mask = 0, pos_changed = 0, dz_changed = 0, hole_check_mask = 0;

        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            const int c = icr[k];
            if (c == 0) { status_out[k] = 6; amask &= ~bit; continue; }
            const int tq = tq_arr[k];
            if (tq) { if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
            else    { if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
            const int is_eq = ((ct2_zero_bits & bit) != 0) && (c == (tq ? 4 : 3));
            if (is_eq) {
                nz_a[k] = 0.0; pos_changed = 1;
                if (mirror_eq) { rdz[k] = fabs(rdz[k]); dz_changed = 1; }
            }
            /* All phi faces meet on the axis. Keep the remaining crossings at zero distance. */
            if (c >= 5 && nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k] < 1.e-28*nz_a[k]*nz_a[k]) {
                nx_a[k] = ny_a[k] = 0.0; pos_changed = 1;
            }
            if (c == 1) {
                if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                else {
                    const double d = 1.0 - margin_small;
                    nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            } else if (c == 2) {
                if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                else {
                    const double d = 1.0 + margin_small;
                    nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 2; amask &= ~bit; hole_check_mask |= bit;
                }
            } else if (c == 3) {
                if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                else {
                    const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                    const double d  = margin_small * nz_a[k] / rc;
                    nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            } else if (c == 4) {
                if (is_eq && mirror_eq) { /* stay */ }
                else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                else {
                    const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                    const double d  = margin_small * nz_a[k] / rc;
                    nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            } else if (c == 5) {
                if (iz_a[k] > 1) { iz_a[k] -= 1; ic_a[k] -= nxy; }
                else if (cyclic_phi) { iz_a[k] = nz; ic_a[k] += (nz - 1) * nxy; }
                else {
                    const double ox = nx_a[k], oy = ny_a[k];
                    nx_a[k] = ox + margin_small * oy; ny_a[k] = oy - margin_small * ox; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            } else {
                if (iz_a[k] < nz) { iz_a[k] += 1; ic_a[k] += nxy; }
                else if (cyclic_phi) { iz_a[k] = 1; ic_a[k] -= (nz - 1) * nxy; }
                else {
                    const double ox = nx_a[k], oy = ny_a[k];
                    nx_a[k] = ox - margin_small * oy; ny_a[k] = oy + margin_small * ox; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; iz_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            }
        }

        if (pos_changed) { vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a); }
        else             { vx = vnx; vy = vny; vz = vnz; }
        if (dz_changed) vdz = _mm256_loadu_pd(rdz);

        if (do_celldxmin) {
            if (hole_check_mask != 0) {
                double cdx_a[4];
                _mm256_storeu_pd(cdx_a, vcdx);
                for (int k = 0; k < 4; ++k) {
                    const int bit = 1 << k;
                    if (!(hole_check_mask & bit)) continue;
                    const double dotp = rdx[k]*nx_a[k] + rdy[k]*ny_a[k] + rdz[k]*nz_a[k];
                    const double bx = nx_a[k] - dotp * rdx[k], by = ny_a[k] - dotp * rdy[k], bz = nz_a[k] - dotp * rdz[k];
                    if (bx*bx + by*by + bz*bz <= rin2) {
                        if (cav_dx < cdx_a[k]) cdx_a[k] = cav_dx;
                        if (refine_thresh > 0.0 && refine_thresh > cdx_a[k] * refine_crit) {
                            status_out[k] = 5; vac_mask &= ~bit;
                        }
                    }
                }
                vcdx = _mm256_loadu_pd(cdx_a);
            }
            if (amask != 0) {
                m_act = mask4_from_bits(amask);
                const int nx0 = (amask & 1) ? ix_a[0] : 1, nx1 = (amask & 2) ? ix_a[1] : 1;
                const int nx2 = (amask & 4) ? ix_a[2] : 1, nx3 = (amask & 8) ? ix_a[3] : 1;
                const int ny0 = (amask & 1) ? iy_a[0] : 1, ny1 = (amask & 2) ? iy_a[1] : 1;
                const int ny2 = (amask & 4) ? iy_a[2] : 1, ny3 = (amask & 8) ? iy_a[3] : 1;
                const __m256d vdumr = _mm256_set_pd(sph_dumr[nx3-1], sph_dumr[nx2-1], sph_dumr[nx1-1], sph_dumr[nx0-1]);
                const __m256d vrc   = _mm256_set_pd(sph_rc[nx3-1],   sph_rc[nx2-1],   sph_rc[nx1-1],   sph_rc[nx0-1]);
                const __m256d vtht  = _mm256_set_pd(sph_tht[ny3-1],  sph_tht[ny2-1],  sph_tht[ny1-1],  sph_tht[ny0-1]);
                const __m256d vthp  = _mm256_set_pd(sph_thp[ny3-1],  sph_thp[ny2-1],  sph_thp[ny1-1],  sph_thp[ny0-1]);
                const __m256d vdumt = _mm256_mul_pd(vrc, vtht);
                const __m256d vdump = _mm256_mul_pd(vrc, vthp);
                const __m256d vr2   = _mm256_fmadd_pd(vx, vx, _mm256_fmadd_pd(vy, vy, _mm256_mul_pd(vz, vz)));
                const __m256d vr    = _mm256_sqrt_pd(vr2);
                const __m256d vdot  = _mm256_fmadd_pd(vdx, vx, _mm256_fmadd_pd(vdy, vy, _mm256_mul_pd(vdz, vz)));
                const __m256d vproj = _mm256_div_pd(_mm256_and_pd(vdot, vabsm), vr);
                const __m256d vmix  = _mm256_mul_pd(_mm256_fmadd_pd(vaz, vdumt, _mm256_mul_pd(v1maz, vdump)), vproj);
                const __m256d vcand = _mm256_max_pd(vdumr, _mm256_min_pd(_mm256_min_pd(vdumt, vdump), vmix));
                vcdx = _mm256_blendv_pd(vcdx, _mm256_min_pd(vcdx, vcand), m_act);
                if (refine_thresh > 0.0) {
                    const __m256d m_ab = _mm256_and_pd(m_act, _mm256_cmp_pd(vthr, _mm256_mul_pd(vcdx, vcrit), _CMP_GT_OQ));
                    const int ab_bits  = _mm256_movemask_pd(m_ab);
                    if (ab_bits != 0) {
                        for (int k = 0; k < 4; ++k) if (ab_bits & (1 << k)) { status_out[k] = 5; amask &= ~(1 << k); }
                    }
                }
            }
        }

        if (vac_mask != 0 || amask == 0) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(dsend, vdsend);
            if (mode == 2) {
                _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
                _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
            } else {
                _mm256_storeu_pd(intens, vint);
            }
            if (do_celldxmin) _mm256_storeu_pd(celldxmin, vcdx);
            for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k]; }
            return vac_mask;
        }
        m_act = mask4_from_bits(amask);
    }

    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(dsend, vdsend);
    if (mode == 2) {
        _mm256_storeu_pd(intens +  0, vst0); _mm256_storeu_pd(intens +  4, vst1);
        _mm256_storeu_pd(intens +  8, vst2); _mm256_storeu_pd(intens + 12, vst3);
    } else {
        _mm256_storeu_pd(intens, vint);
    }
    if (do_celldxmin) _mm256_storeu_pd(celldxmin, vcdx);
    for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; iz[k] = iz_a[k]; icell[k] = ic_a[k]; }
    return 0;
#else
    (void)nx; (void)ny; (void)nz; (void)mirror_eq; (void)cyclic_phi;
    (void)active_mask; (void)mode; (void)do_celldxmin; (void)refine_thresh; (void)refine_crit;
    (void)rin2; (void)cav_dx; (void)rsq; (void)th; (void)ph; (void)topq;
    (void)sph_rc; (void)sph_dumr; (void)sph_tht; (void)sph_thp; (void)alp; (void)src;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)dxy2; (void)dz2; (void)dsend; (void)intens; (void)celldxmin;
    (void)taustop; (void)xstop; (void)ystop; (void)zstop; (void)ix; (void)iy; (void)iz; (void)icell;
    for (int k = 0; k < 4; ++k) if (active_mask & (1 << k)) status_out[k] = 3;
    return active_mask & 15;
#endif
}


/* ============================================================================
 * 4-ray AVX2 single-wavelength 2nd-order camera walker for 2D regular
 * spherical grids (Step 3A: cam4_mode = 11, accelerates img_2nd).
 * ============================================================================ */
int radmc_cam_trace4_2nd_spher2d_avx2(
    int nx, int ny, int mirror_eq, int active_mask, int interp_jnu, int do_celldxmin,
    double maxda_val, double refine_thresh, double refine_crit, double rin2, double cav_dx,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    const double * __restrict xi_x,
    const double * __restrict invdxi_x,
    const double * __restrict xi_y,
    const double * __restrict invdxi_y,
    const double * __restrict sph_rc,
    const double * __restrict sph_dumr,
    const double * __restrict sph_tht,
    const double * __restrict sph_thp,
    const double * __restrict vanu,
    const double * __restrict vsnu,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, double * __restrict rdz,
    const double * __restrict dxy2, const double * __restrict dz2,
    double * __restrict dsend,
    double * __restrict intens,
    double * __restrict anu_p, double * __restrict snu_p, double * __restrict jnu_p,
    double * __restrict celldxmin,
    int * __restrict ix, int * __restrict iy, int * __restrict icell,
    int * __restrict status_out)
{
    const double margin_small = 5.0e-12;
    const double pihalf       = 1.57079632679489661923132169163975144;
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vone   = _mm256_set1_pd(1.0);
    const __m256d vhalf  = _mm256_set1_pd(0.5);
    const __m256d vtwo   = _mm256_set1_pd(2.0);
    const __m256d v1e50  = _mm256_set1_pd(1.0e50);
    const __m256d vabsm  = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7fffffffffffffffLL));
    const __m256d vthr   = _mm256_set1_pd(refine_thresh);
    const __m256d vcrit  = _mm256_set1_pd(refine_crit);
    const __m256d vmaxda = _mm256_set1_pd(maxda_val);
    const int has_maxda  = (maxda_val > 0.0);
    const int nnx        = nx + 1;

    int amask = active_mask & 15;
    if (amask == 0) return 0;

    __m256d m_act  = mask4_from_bits(amask);
    __m256d vx     = _mm256_loadu_pd(rx);
    __m256d vy     = _mm256_loadu_pd(ry);
    __m256d vz     = _mm256_loadu_pd(rz);
    const __m256d vdx   = _mm256_loadu_pd(rdx);
    const __m256d vdy   = _mm256_loadu_pd(rdy);
    __m256d vdz         = _mm256_loadu_pd(rdz);
    const __m256d vdxy2 = _mm256_loadu_pd(dxy2);
    const __m256d vdz2  = _mm256_loadu_pd(dz2);
    __m256d vdsend = _mm256_loadu_pd(dsend);
    __m256d vint   = _mm256_loadu_pd(intens);
    __m256d vap    = _mm256_loadu_pd(anu_p);
    __m256d vsp    = _mm256_loadu_pd(snu_p);
    __m256d vjp    = _mm256_loadu_pd(jnu_p);
    __m256d vcdx   = do_celldxmin ? _mm256_loadu_pd(celldxmin) : _mm256_set1_pd(1.0e99);
    const __m256d vaz   = _mm256_and_pd(vdz, vabsm);
    const __m256d v1maz = _mm256_sub_pd(vone, vaz);

    int ix_a[4] = { ix[0], ix[1], ix[2], ix[3] };
    int iy_a[4] = { iy[0], iy[1], iy[2], iy[3] };
    int ic_a[4] = { icell[0], icell[1], icell[2], icell[3] };

    for (int step = 0; step < 100000; ++step) {
        const int ix0 = (amask & 1) ? ix_a[0] : 1, ix1 = (amask & 2) ? ix_a[1] : 1;
        const int ix2 = (amask & 4) ? ix_a[2] : 1, ix3 = (amask & 8) ? ix_a[3] : 1;
        const int iy0 = (amask & 1) ? iy_a[0] : 1, iy1 = (amask & 2) ? iy_a[1] : 1;
        const int iy2 = (amask & 4) ? iy_a[2] : 1, iy3 = (amask & 8) ? iy_a[3] : 1;

        const __m256d vxy2   = _mm256_fmadd_pd(vx, vx, _mm256_mul_pd(vy, vy));
        const __m256d vz2    = _mm256_mul_pd(vz, vz);
        const __m256d vr02   = _mm256_add_pd(vxy2, vz2);
        const __m256d vxydot = _mm256_fmadd_pd(vx, vdx, _mm256_mul_pd(vy, vdy));
        const __m256d vzdz   = _mm256_mul_pd(vz, vdz);
        const __m256d vx0dot = _mm256_add_pd(vxydot, vzdz);
        const __m256d vbase  = _mm256_fmsub_pd(vx0dot, vx0dot, vr02);
        const __m256d vnx0d  = _mm256_sub_pd(vzero, vx0dot);

        const __m256d vrsq_in  = _mm256_set_pd(rsq[ix3 - 1], rsq[ix2 - 1], rsq[ix1 - 1], rsq[ix0 - 1]);
        const __m256d vrsq_out = _mm256_set_pd(rsq[ix3],     rsq[ix2],     rsq[ix1],     rsq[ix0]);
        const __m256d vdet_in  = _mm256_add_pd(vbase, vrsq_in);
        const __m256d vdet_out = _mm256_add_pd(vbase, vrsq_out);
        const __m256d m_hit_in = _mm256_and_pd(
            _mm256_cmp_pd(vx0dot, vzero, _CMP_LT_OQ),
            _mm256_cmp_pd(vdet_in, vzero, _CMP_GT_OQ));
        const __m256d m_out_pos = _mm256_cmp_pd(vdet_out, vzero, _CMP_GT_OQ);
        const __m256d vdet_r = _mm256_blendv_pd(vdet_out, vdet_in, m_hit_in);
        const __m256d vsq_r  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet_r));
        const __m256d vds_in  = _mm256_max_pd(vzero, _mm256_sub_pd(vnx0d, vsq_r));
        const __m256d vds_out = _mm256_max_pd(vzero,
            _mm256_blendv_pd(vnx0d, _mm256_add_pd(vnx0d, vsq_r), m_out_pos));
        __m256d vcross_ds = _mm256_blendv_pd(vds_out, vds_in, m_hit_in);

        const int hit_in_bits = _mm256_movemask_pd(m_hit_in);
        int icr[4] = {
            (hit_in_bits & 1) ? 1 : 2, (hit_in_bits & 2) ? 1 : 2,
            (hit_in_bits & 4) ? 1 : 2, (hit_in_bits & 8) ? 1 : 2
        };

        const __m256d tr0 = _mm256_loadu_pd(th + (size_t)(iy0 - 1) * 4);
        const __m256d tr1 = _mm256_loadu_pd(th + (size_t)(iy1 - 1) * 4);
        const __m256d tr2 = _mm256_loadu_pd(th + (size_t)(iy2 - 1) * 4);
        const __m256d tr3 = _mm256_loadu_pd(th + (size_t)(iy3 - 1) * 4);
        const __m256d tt0 = _mm256_unpacklo_pd(tr0, tr1);
        const __m256d tt1 = _mm256_unpackhi_pd(tr0, tr1);
        const __m256d tt2 = _mm256_unpacklo_pd(tr2, tr3);
        const __m256d tt3 = _mm256_unpackhi_pd(tr2, tr3);
        const __m256d vst2_1 = _mm256_permute2f128_pd(tt0, tt2, 0x20);
        const __m256d vct2_1 = _mm256_permute2f128_pd(tt1, tt3, 0x20);
        const __m256d vst2_2 = _mm256_permute2f128_pd(tt0, tt2, 0x31);
        const __m256d vct2_2 = _mm256_permute2f128_pd(tt1, tt3, 0x31);
        const int tq_arr[4] = { topq[iy0 - 1], topq[iy1 - 1], topq[iy2 - 1], topq[iy3 - 1] };

        const __m256d m_ct2_zero = _mm256_cmp_pd(vct2_2, vzero, _CMP_EQ_OQ);
        const int ct2_zero_bits  = _mm256_movemask_pd(m_ct2_zero);
        if (ct2_zero_bits) {
            const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
            const __m256d vdz_safe = _mm256_blendv_pd(vone, vdz, m_dz_nz);
            const __m256d vds_eq   = _mm256_div_pd(_mm256_sub_pd(vzero, vz), vdz_safe);
            const __m256d m_eq_hit = _mm256_and_pd(
                _mm256_and_pd(m_ct2_zero, m_dz_nz),
                _mm256_and_pd(_mm256_cmp_pd(vds_eq, vzero, _CMP_GT_OQ),
                              _mm256_cmp_pd(vds_eq, vcross_ds, _CMP_LT_OQ)));
            const int eq_bits = _mm256_movemask_pd(m_eq_hit);
            if (eq_bits) {
                vcross_ds = _mm256_blendv_pd(vcross_ds, vds_eq, m_eq_hit);
                const int zneg_bits = _mm256_movemask_pd(_mm256_cmp_pd(vz, vzero, _CMP_LT_OQ));
                for (int k = 0; k < 4; ++k) if (eq_bits & (1 << k)) icr[k] = (zneg_bits & (1 << k)) ? 3 : 4;
            }
        }
        {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_1, vdxy2, _mm256_mul_pd(vst2_1, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_1, vxydot, _mm256_mul_pd(vst2_1, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_1, vxy2, _mm256_mul_pd(vst2_1, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = cone_entry_mask(vst2_1, vct2_1, vxy2, vpa, vdet);
            const __m256d m_hb_lt = _mm256_cmp_pd(vhb, vzero, _CMP_LT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_fmadd_pd(vcross_ds, vhb, vpc);
            const __m256d vqa  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_lt, _mm256_cmp_pd(vpc, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_LE_OQ))));
            const __m256d vrhs = _mm256_sub_pd(_mm256_sub_pd(vzero, _mm256_mul_pd(vpa, vcross_ds)), vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_lt, _mm256_cmp_pd(vpa, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_LE_OQ))));
            const __m256d m_c1 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c1)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vzero, _mm256_add_pd(vhb, vsq)), vpc, m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_sub_pd(vsq, vhb), m_a);
                const __m256d vds1 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c1));
                const __m256d m_win = _mm256_and_pd(m_c1, _mm256_cmp_pd(vds1, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds1, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 3 : 4;
                }
            }
        }
        if (ct2_zero_bits != 15) {
            const __m256d vpa  = _mm256_fmsub_pd(vct2_2, vdxy2, _mm256_mul_pd(vst2_2, vdz2));
            const __m256d vhb  = _mm256_fmsub_pd(vct2_2, vxydot, _mm256_mul_pd(vst2_2, vzdz));
            const __m256d vpc  = _mm256_fmsub_pd(vct2_2, vxy2, _mm256_mul_pd(vst2_2, vz2));
            const __m256d vdet = _mm256_fnmadd_pd(vpa, vpc, _mm256_mul_pd(vhb, vhb));
            const __m256d m_ok = _mm256_andnot_pd(m_ct2_zero, _mm256_cmp_pd(vdet, vzero, _CMP_GT_OQ));
            const __m256d m_hb_gt = _mm256_cmp_pd(vhb, vzero, _CMP_GT_OQ);
            const __m256d m_big   = _mm256_cmp_pd(vcross_ds, v1e50, _CMP_GE_OQ);
            const __m256d vlhs = _mm256_sub_pd(_mm256_sub_pd(vzero, vpc), _mm256_mul_pd(vcross_ds, vhb));
            const __m256d vqa  = _mm256_fmsub_pd(_mm256_fmadd_pd(vpa, vcross_ds, vhb), vcross_ds, vlhs);
            const __m256d m_a  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_and_pd(m_hb_gt, _mm256_cmp_pd(vpc, vzero, _CMP_LT_OQ))),
                _mm256_or_pd(m_big, _mm256_or_pd(_mm256_cmp_pd(vlhs, vzero, _CMP_LT_OQ), _mm256_cmp_pd(vqa, vzero, _CMP_GE_OQ))));
            const __m256d vrhs = _mm256_fmadd_pd(vpa, vcross_ds, vhb);
            const __m256d vqb  = _mm256_fmadd_pd(_mm256_fmadd_pd(vpa, vcross_ds, _mm256_mul_pd(vtwo, vhb)), vcross_ds, vpc);
            const __m256d m_b  = _mm256_and_pd(_mm256_and_pd(m_ok, _mm256_andnot_pd(m_hb_gt, _mm256_cmp_pd(vpa, vzero, _CMP_GT_OQ))),
                _mm256_or_pd(m_big, _mm256_and_pd(_mm256_cmp_pd(vrhs, vzero, _CMP_GT_OQ), _mm256_cmp_pd(vqb, vzero, _CMP_GE_OQ))));
            const __m256d m_c2 = _mm256_or_pd(m_a, m_b);
            if (_mm256_movemask_pd(m_c2)) {
                const __m256d vsq  = _mm256_sqrt_pd(_mm256_max_pd(vzero, vdet));
                const __m256d vnum = _mm256_blendv_pd(_mm256_sub_pd(vsq, vhb), _mm256_sub_pd(vzero, vpc), m_a);
                const __m256d vden = _mm256_blendv_pd(vpa, _mm256_add_pd(vhb, vsq), m_a);
                const __m256d vds2 = _mm256_div_pd(vnum, _mm256_blendv_pd(vone, vden, m_c2));
                const __m256d m_win = _mm256_and_pd(m_c2, _mm256_cmp_pd(vds2, vcross_ds, _CMP_LT_OQ));
                const int wbits = _mm256_movemask_pd(m_win);
                if (wbits) {
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds2, m_win);
                    for (int k = 0; k < 4; ++k) if (wbits & (1 << k)) icr[k] = tq_arr[k] ? 4 : 3;
                }
            }
        }

        /* Optional max_dphi step limiter (matches amrray_step_spher_2d_reg) */
        int mp_bits = 0;
        if (has_maxda) {
            const __m256d vcross2 = _mm256_max_pd(vzero, _mm256_fnmadd_pd(vx0dot, vx0dot, vr02));
            const __m256d vmr02   = _mm256_mul_pd(vmaxda, vr02);
            const __m256d vcds2   = _mm256_mul_pd(vcross2, _mm256_mul_pd(vcross_ds, vcross_ds));
            const __m256d m_chk   = _mm256_and_pd(m_act, _mm256_cmp_pd(vcds2, _mm256_mul_pd(vmr02, vmr02), _CMP_GT_OQ));
            if (_mm256_movemask_pd(m_chk) != 0) {
                const __m256d vr0  = _mm256_sqrt_pd(vr02);
                const __m256d vrhs = _mm256_mul_pd(vmaxda, _mm256_mul_pd(vr0, _mm256_add_pd(vr0, vcross_ds)));
                const __m256d m_mp = _mm256_and_pd(m_chk, _mm256_cmp_pd(vcds2, _mm256_mul_pd(vrhs, vrhs), _CMP_GT_OQ));
                mp_bits = _mm256_movemask_pd(m_mp);
                if (mp_bits != 0) {
                    const __m256d vds_mp = _mm256_div_pd(vrhs, _mm256_sqrt_pd(_mm256_max_pd(vcross2, _mm256_set1_pd(1.0e-300))));
                    vcross_ds = _mm256_blendv_pd(vcross_ds, vds_mp, m_mp);
                    for (int k = 0; k < 4; ++k) if (mp_bits & (1 << k)) icr[k] = 0;
                }
            }
        }

        const __m256d m_end = _mm256_and_pd(m_act, _mm256_cmp_pd(vcross_ds, vdsend, _CMP_GT_OQ));
        const int end_bits  = _mm256_movemask_pd(m_end);
        if (__builtin_expect(end_bits != 0, 0)) {
            vcross_ds = _mm256_blendv_pd(vcross_ds, vdsend, m_end);
            for (int k = 0; k < 4; ++k) if (end_bits & (1 << k)) { icr[k] = 0; mp_bits &= ~(1 << k); }
        }

        const __m256d vnx = _mm256_fmadd_pd(vcross_ds, vdx, vx);
        const __m256d vny = _mm256_fmadd_pd(vcross_ds, vdy, vy);
        const __m256d vnz = _mm256_fmadd_pd(vcross_ds, vdz, vz);
        vdsend = _mm256_blendv_pd(vdsend, _mm256_sub_pd(vdsend, vcross_ds), m_act);

        double nx_a[4], ny_a[4], nz_a[4], r_a[4];
        _mm256_storeu_pd(nx_a, vnx);
        _mm256_storeu_pd(ny_a, vny);
        _mm256_storeu_pd(nz_a, vnz);
        const __m256d vr_new = _mm256_sqrt_pd(_mm256_fmadd_pd(vnx, vnx, _mm256_fmadd_pd(vny, vny, _mm256_mul_pd(vnz, vnz))));
        _mm256_storeu_pd(r_a, vr_new);

        /* Z-clamp & equator check before vertex interpolation (matches amrray_step_spher_2d_reg) */
        int pos_changed = 0, dz_changed = 0, is_eq_mask = 0;
        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            const int tq = tq_arr[k];
            if (tq) { if (nz_a[k] < 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
            else    { if (nz_a[k] > 0.0) { nz_a[k] = 0.0; pos_changed = 1; } }
            const int is_eq = ((ct2_zero_bits & bit) != 0) && (icr[k] == (tq ? 4 : 3));
            if (is_eq) {
                is_eq_mask |= bit;
                nz_a[k] = 0.0; pos_changed = 1;
                if (mirror_eq) { rdz[k] = fabs(rdz[k]); dz_changed = 1; }
            }
        }

        /* Evaluate vertex-interpolated (ac, sc, jc) on CURRENT cell (ix_a, iy_a) */
        double ac_a[4] = {0.0, 0.0, 0.0, 0.0};
        double sc_a[4] = {0.0, 0.0, 0.0, 0.0};
        double jc_a[4] = {0.0, 0.0, 0.0, 0.0};
        for (int k = 0; k < 4; ++k) {
            if (!(amask & (1 << k))) continue;
            const int ixx = ix_a[k], iyy = iy_a[k], c = icr[k];
            double ac_v, sv_v;
            if (c == 1 || c == 2) {
                double th_v;
                if (nz_a[k] == 0.0) th_v = pihalf;
                else {
                    double ct = nz_a[k] / (r_a[k] + 1.0e-199);
                    if (ct > 1.0) ct = 1.0; else if (ct < -1.0) ct = -1.0;
                    th_v = acos(ct);
                }
                const double ey = (th_v - xi_y[iyy - 1]) * invdxi_y[iyy - 1];
                const double ey1 = 1.0 - ey;
                const int iv1 = (ixx + (c - 1) - 1) + (iyy - 1) * nnx;
                const int iv2 = iv1 + nnx;
                ac_v = ey1 * vanu[iv1] + ey * vanu[iv2];
                sv_v = ey1 * vsnu[iv1] + ey * vsnu[iv2];
            } else if (c == 3 || c == 4) {
                const double ex  = (r_a[k] - xi_x[ixx - 1]) * invdxi_x[ixx - 1];
                const double ex1 = 1.0 - ex;
                const int iv1 = (ixx - 1) + (iyy - 1 + (c - 3)) * nnx;
                const int iv2 = iv1 + 1;
                ac_v = ex1 * vanu[iv1] + ex * vanu[iv2];
                sv_v = ex1 * vsnu[iv1] + ex * vsnu[iv2];
            } else { /* c == 0: interior hitmaxphi or dsend arrival */
                const double ex  = (r_a[k] - xi_x[ixx - 1]) * invdxi_x[ixx - 1];
                const double ex1 = 1.0 - ex;
                double th_v;
                if (nz_a[k] == 0.0) th_v = pihalf;
                else {
                    double ct = nz_a[k] / (r_a[k] + 1.0e-199);
                    if (ct > 1.0) ct = 1.0; else if (ct < -1.0) ct = -1.0;
                    th_v = acos(ct);
                }
                const double ey  = (th_v - xi_y[iyy - 1]) * invdxi_y[iyy - 1];
                const double ey1 = 1.0 - ey;
                const int iv1 = (ixx - 1) + (iyy - 1) * nnx;
                const int iv2 = iv1 + nnx;
                const int iv3 = iv1 + 1;
                const int iv4 = iv2 + 1;
                const double w1 = ex1 * ey1, w2 = ex1 * ey, w3 = ex * ey1, w4 = ex * ey;
                ac_v = w1 * vanu[iv1] + w2 * vanu[iv2] + w3 * vanu[iv3] + w4 * vanu[iv4];
                sv_v = w1 * vsnu[iv1] + w2 * vsnu[iv2] + w3 * vsnu[iv3] + w4 * vsnu[iv4];
            }
            ac_a[k] = ac_v;
            if (interp_jnu) {
                jc_a[k] = sv_v;
                sc_a[k] = sv_v / (ac_v + 1.0e-99);
            } else {
                sc_a[k] = sv_v;
                jc_a[k] = sv_v * (ac_v + 1.0e-99);
            }
        }

        const __m256d vac = _mm256_loadu_pd(ac_a);
        const __m256d vsc = _mm256_loadu_pd(sc_a);
        const __m256d vjc = _mm256_loadu_pd(jc_a);
        const __m256d vhds = _mm256_and_pd(m_act, _mm256_mul_pd(vhalf, vcross_ds));
        const __m256d vint_new = rt2nd_step4_general(vint, vap, vac, vsp, vsc, vjp, vjc, vhds, interp_jnu);
        vint = _mm256_blendv_pd(vint, vint_new, m_act);
        vap  = _mm256_blendv_pd(vap, vac, m_act);
        vsp  = _mm256_blendv_pd(vsp, vsc, m_act);
        vjp  = _mm256_blendv_pd(vjp, vjc, m_act);

        /* Advance cells & handle exits / vacuum */
        int vac_mask = 0, hole_check_mask = 0;
        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            const int c = icr[k];
            if (c == 0) {
                if (end_bits & bit) { status_out[k] = 6; amask &= ~bit; }
                /* else hitmaxphi: stay in same cell! */
                continue;
            }
            if (c == 1) {
                if (ix_a[k] > 1) { ix_a[k] -= 1; ic_a[k] -= 1; }
                else {
                    const double d = 1.0 - margin_small;
                    nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            } else if (c == 2) {
                if (ix_a[k] < nx) { ix_a[k] += 1; ic_a[k] += 1; }
                else {
                    const double d = 1.0 + margin_small;
                    nx_a[k] *= d; ny_a[k] *= d; nz_a[k] *= d; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 2; amask &= ~bit; hole_check_mask |= bit;
                }
            } else if (c == 3) {
                if (iy_a[k] > 1) { iy_a[k] -= 1; ic_a[k] -= nx; }
                else {
                    const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                    const double d  = margin_small * nz_a[k] / rc;
                    nx_a[k] -= nx_a[k] * d; ny_a[k] -= ny_a[k] * d; nz_a[k] += margin_small * rc; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            } else { /* c == 4 */
                if ((is_eq_mask & bit) && mirror_eq) { /* stay */ }
                else if (iy_a[k] < ny) { iy_a[k] += 1; ic_a[k] += nx; }
                else {
                    const double rc = sqrt(nx_a[k]*nx_a[k] + ny_a[k]*ny_a[k]);
                    const double d  = margin_small * nz_a[k] / rc;
                    nx_a[k] += nx_a[k] * d; ny_a[k] += ny_a[k] * d; nz_a[k] -= margin_small * rc; pos_changed = 1;
                    ix_a[k] = -1; iy_a[k] = -1; ic_a[k] = 0;
                    status_out[k] = 3; amask &= ~bit; vac_mask |= bit; hole_check_mask |= bit;
                }
            }
        }

        if (pos_changed) { vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a); }
        else             { vx = vnx; vy = vny; vz = vnz; }
        if (dz_changed) vdz = _mm256_loadu_pd(rdz);

        if (do_celldxmin) {
            if (hole_check_mask != 0) {
                double cdx_a[4];
                _mm256_storeu_pd(cdx_a, vcdx);
                for (int k = 0; k < 4; ++k) {
                    const int bit = 1 << k;
                    if (!(hole_check_mask & bit)) continue;
                    const double dotp = rdx[k]*nx_a[k] + rdy[k]*ny_a[k] + rdz[k]*nz_a[k];
                    const double bx = nx_a[k] - dotp * rdx[k], by = ny_a[k] - dotp * rdy[k], bz = nz_a[k] - dotp * rdz[k];
                    if (bx*bx + by*by + bz*bz <= rin2) {
                        if (cav_dx < cdx_a[k]) cdx_a[k] = cav_dx;
                        if (refine_thresh > 0.0 && refine_thresh > cdx_a[k] * refine_crit) {
                            status_out[k] = 5; vac_mask &= ~bit;
                        }
                    }
                }
                vcdx = _mm256_loadu_pd(cdx_a);
            }
            if (amask != 0) {
                m_act = mask4_from_bits(amask);
                const int nx0 = (amask & 1) ? ix_a[0] : 1, nx1 = (amask & 2) ? ix_a[1] : 1;
                const int nx2 = (amask & 4) ? ix_a[2] : 1, nx3 = (amask & 8) ? ix_a[3] : 1;
                const int ny0 = (amask & 1) ? iy_a[0] : 1, ny1 = (amask & 2) ? iy_a[1] : 1;
                const int ny2 = (amask & 4) ? iy_a[2] : 1, ny3 = (amask & 8) ? iy_a[3] : 1;
                const __m256d vdumr = _mm256_set_pd(sph_dumr[nx3-1], sph_dumr[nx2-1], sph_dumr[nx1-1], sph_dumr[nx0-1]);
                const __m256d vrc   = _mm256_set_pd(sph_rc[nx3-1],   sph_rc[nx2-1],   sph_rc[nx1-1],   sph_rc[nx0-1]);
                const __m256d vtht  = _mm256_set_pd(sph_tht[ny3-1],  sph_tht[ny2-1],  sph_tht[ny1-1],  sph_tht[ny0-1]);
                const __m256d vthp  = _mm256_set_pd(sph_thp[ny3-1],  sph_thp[ny2-1],  sph_thp[ny1-1],  sph_thp[ny0-1]);
                const __m256d vdumt = _mm256_mul_pd(vrc, vtht);
                const __m256d vdump = _mm256_mul_pd(vrc, vthp);
                const __m256d vr_c  = pos_changed ? _mm256_sqrt_pd(_mm256_fmadd_pd(vx, vx, _mm256_fmadd_pd(vy, vy, _mm256_mul_pd(vz, vz)))) : vr_new;
                const __m256d vdot  = _mm256_fmadd_pd(vdx, vx, _mm256_fmadd_pd(vdy, vy, _mm256_mul_pd(vdz, vz)));
                const __m256d vproj = _mm256_div_pd(_mm256_and_pd(vdot, vabsm), vr_c);
                const __m256d vmix  = _mm256_mul_pd(_mm256_fmadd_pd(vaz, vdumt, _mm256_mul_pd(v1maz, vdump)), vproj);
                const __m256d vcand = _mm256_max_pd(vdumr, _mm256_min_pd(_mm256_min_pd(vdumt, vdump), vmix));
                vcdx = _mm256_blendv_pd(vcdx, _mm256_min_pd(vcdx, vcand), m_act);
                if (refine_thresh > 0.0) {
                    const __m256d m_ab = _mm256_and_pd(m_act, _mm256_cmp_pd(vthr, _mm256_mul_pd(vcdx, vcrit), _CMP_GT_OQ));
                    const int ab_bits  = _mm256_movemask_pd(m_ab);
                    if (ab_bits != 0) {
                        for (int k = 0; k < 4; ++k) if (ab_bits & (1 << k)) { status_out[k] = 5; amask &= ~(1 << k); }
                    }
                }
            }
        }

        if (vac_mask != 0 || amask == 0) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(dsend, vdsend); _mm256_storeu_pd(intens, vint);
            _mm256_storeu_pd(anu_p, vap); _mm256_storeu_pd(snu_p, vsp); _mm256_storeu_pd(jnu_p, vjp);
            if (do_celldxmin) _mm256_storeu_pd(celldxmin, vcdx);
            for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k]; }
            return vac_mask;
        }
        m_act = mask4_from_bits(amask);
    }

    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(dsend, vdsend); _mm256_storeu_pd(intens, vint);
    _mm256_storeu_pd(anu_p, vap); _mm256_storeu_pd(snu_p, vsp); _mm256_storeu_pd(jnu_p, vjp);
    if (do_celldxmin) _mm256_storeu_pd(celldxmin, vcdx);
    for (int k = 0; k < 4; ++k) { ix[k] = ix_a[k]; iy[k] = iy_a[k]; icell[k] = ic_a[k]; }
    return 0;
#else
    (void)nx; (void)ny; (void)mirror_eq; (void)active_mask; (void)interp_jnu; (void)do_celldxmin;
    (void)maxda_val; (void)refine_thresh; (void)refine_crit; (void)rin2; (void)cav_dx;
    (void)rsq; (void)th; (void)topq; (void)xi_x; (void)invdxi_x; (void)xi_y; (void)invdxi_y;
    (void)sph_rc; (void)sph_dumr; (void)sph_tht; (void)sph_thp; (void)vanu; (void)vsnu;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)dxy2; (void)dz2; (void)dsend; (void)intens; (void)anu_p; (void)snu_p; (void)jnu_p;
    (void)celldxmin; (void)ix; (void)iy; (void)icell;
    for (int k = 0; k < 4; ++k) if (active_mask & (1 << k)) status_out[k] = 3;
    return active_mask & 15;
#endif
}


/* ============================================================================
 * 4-ray AVX2 single-wavelength 2nd-order camera walker for flat 3D Cartesian
 * AMR grids (Step 3A: cam4_mode = 13, accelerates amr_img2).
 * ============================================================================ */
int radmc_cam_trace4_2nd_cart_amr_avx2(
    int xdim, int ydim, int zdim, int active_mask, int interp_jnu,
    int do_celldxmin, int abort_level,
    const double * __restrict leaf_bounds,
    const int * __restrict leaf_info,
    const double * __restrict node_xc,
    const int * __restrict node_child,
    const int * __restrict cell_corners,
    const double * __restrict vanu,
    const double * __restrict vsnu,
    double * __restrict rx, double * __restrict ry, double * __restrict rz,
    const double * __restrict rdx, const double * __restrict rdy, const double * __restrict rdz,
    const double * __restrict invdx, const double * __restrict invdy, const double * __restrict invdz,
    double * __restrict dsend,
    double * __restrict intens,
    double * __restrict anu_p, double * __restrict snu_p, double * __restrict jnu_p,
    int * __restrict deepest_lvl,
    int * __restrict icell,
    int * __restrict status_out)
{
    status_out[0] = 0; status_out[1] = 0; status_out[2] = 0; status_out[3] = 0;

#if RADMC_AVX2
    int amask = active_mask & 15;
    if (amask == 0) return 0;

    const __m256d vzero = _mm256_setzero_pd();
    const __m256d vhalf = _mm256_set1_pd(0.5);
    const __m256d v1e99 = _mm256_set1_pd(1.0e99);

    __m256d m_act  = mask4_from_bits(amask);
    __m256d vx     = _mm256_loadu_pd(rx);
    __m256d vy     = _mm256_loadu_pd(ry);
    __m256d vz     = _mm256_loadu_pd(rz);
    const __m256d vdx    = _mm256_loadu_pd(rdx);
    const __m256d vdy    = _mm256_loadu_pd(rdy);
    const __m256d vdz    = _mm256_loadu_pd(rdz);
    const __m256d vinvdx = _mm256_loadu_pd(invdx);
    const __m256d vinvdy = _mm256_loadu_pd(invdy);
    const __m256d vinvdz = _mm256_loadu_pd(invdz);
    __m256d vdsend = _mm256_loadu_pd(dsend);
    __m256d vint   = _mm256_loadu_pd(intens);
    __m256d vap    = _mm256_loadu_pd(anu_p);
    __m256d vsp    = _mm256_loadu_pd(snu_p);
    __m256d vjp    = _mm256_loadu_pd(jnu_p);

    const __m256d m_dx_pos = _mm256_cmp_pd(vdx, vzero, _CMP_GT_OQ);
    const __m256d m_dy_pos = _mm256_cmp_pd(vdy, vzero, _CMP_GT_OQ);
    const __m256d m_dz_pos = _mm256_cmp_pd(vdz, vzero, _CMP_GT_OQ);
    const __m256d m_dx_nz  = _mm256_cmp_pd(vdx, vzero, _CMP_NEQ_OQ);
    const __m256d m_dy_nz  = _mm256_cmp_pd(vdy, vzero, _CMP_NEQ_OQ);
    const __m256d m_dz_nz  = _mm256_cmp_pd(vdz, vzero, _CMP_NEQ_OQ);
    const int dx_pos_bits  = _mm256_movemask_pd(m_dx_pos);
    const int dy_pos_bits  = _mm256_movemask_pd(m_dy_pos);
    const int dz_pos_bits  = _mm256_movemask_pd(m_dz_pos);

    int ic_a[4] = { icell[0], icell[1], icell[2], icell[3] };

    for (int step = 0; step < 100000; ++step) {
        const int ic0 = (amask & 1) ? ic_a[0] : 1, ic1 = (amask & 2) ? ic_a[1] : 1;
        const int ic2 = (amask & 4) ? ic_a[2] : 1, ic3 = (amask & 8) ? ic_a[3] : 1;

        const double *b0 = leaf_bounds + (size_t)(ic0 - 1) * 6;
        const double *b1 = leaf_bounds + (size_t)(ic1 - 1) * 6;
        const double *b2 = leaf_bounds + (size_t)(ic2 - 1) * 6;
        const double *b3 = leaf_bounds + (size_t)(ic3 - 1) * 6;
        const double *bp[4] = { b0, b1, b2, b3 };

        const __m256d vx1 = _mm256_set_pd(b3[0], b2[0], b1[0], b0[0]);
        const __m256d vx2 = _mm256_set_pd(b3[1], b2[1], b1[1], b0[1]);
        const __m256d vy1 = _mm256_set_pd(b3[2], b2[2], b1[2], b0[2]);
        const __m256d vy2 = _mm256_set_pd(b3[3], b2[3], b1[3], b0[3]);
        const __m256d vz1 = _mm256_set_pd(b3[4], b2[4], b1[4], b0[4]);
        const __m256d vz2 = _mm256_set_pd(b3[5], b2[5], b1[5], b0[5]);

        const __m256d vtx = _mm256_blendv_pd(vx1, vx2, m_dx_pos);
        const __m256d vty = _mm256_blendv_pd(vy1, vy2, m_dy_pos);
        const __m256d vtz = _mm256_blendv_pd(vz1, vz2, m_dz_pos);

        const __m256d vdsx = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtx, vx), vinvdx), m_dx_nz);
        const __m256d vdsy = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vty, vy), vinvdy), m_dy_nz);
        const __m256d vdsz = _mm256_blendv_pd(v1e99, _mm256_mul_pd(_mm256_sub_pd(vtz, vz), vinvdz), m_dz_nz);

        const __m256d m_tie = _mm256_and_pd(m_act, _mm256_or_pd(
            _mm256_cmp_pd(vdsx, vdsy, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(vdsx, vdsz, _CMP_EQ_OQ),
                         _mm256_cmp_pd(vdsy, vdsz, _CMP_EQ_OQ))));
        const int tie_bits = _mm256_movemask_pd(m_tie);
        if (__builtin_expect(tie_bits != 0, 0)) {
            _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
            _mm256_storeu_pd(dsend, vdsend); _mm256_storeu_pd(intens, vint);
            _mm256_storeu_pd(anu_p, vap); _mm256_storeu_pd(snu_p, vsp); _mm256_storeu_pd(jnu_p, vjp);
            for (int k = 0; k < 4; ++k) {
                icell[k] = ic_a[k];
                if (tie_bits & (1 << k)) status_out[k] = 4;
            }
            return tie_bits;
        }

        const __m256d m_x_lt_y  = _mm256_cmp_pd(vdsx, vdsy, _CMP_LT_OQ);
        const __m256d vdsxy     = _mm256_blendv_pd(vdsy, vdsx, m_x_lt_y);
        const __m256d m_xy_lt_z = _mm256_cmp_pd(vdsxy, vdsz, _CMP_LT_OQ);
        __m256d vds             = _mm256_blendv_pd(vdsz, vdsxy, m_xy_lt_z);
        const __m256d m_dir_x   = _mm256_and_pd(m_x_lt_y, m_xy_lt_z);
        const __m256d m_dir_y   = _mm256_andnot_pd(m_x_lt_y, m_xy_lt_z);

        const __m256d m_end = _mm256_and_pd(m_act, _mm256_cmp_pd(vds, vdsend, _CMP_GT_OQ));
        const int end_bits  = _mm256_movemask_pd(m_end);
        if (__builtin_expect(end_bits != 0, 0)) vds = _mm256_blendv_pd(vds, vdsend, m_end);

        __m256d vnx = _mm256_blendv_pd(_mm256_min_pd(vx2, _mm256_max_pd(vx1, _mm256_fmadd_pd(vds, vdx, vx))), vtx, m_dir_x);
        __m256d vny = _mm256_blendv_pd(_mm256_min_pd(vy2, _mm256_max_pd(vy1, _mm256_fmadd_pd(vds, vdy, vy))), vty, m_dir_y);
        __m256d vnz = _mm256_blendv_pd(vtz, _mm256_min_pd(vz2, _mm256_max_pd(vz1, _mm256_fmadd_pd(vds, vdz, vz))), m_xy_lt_z);
        if (__builtin_expect(end_bits != 0, 0)) {
            vnx = _mm256_blendv_pd(vnx, _mm256_fmadd_pd(vds, vdx, vx), m_end);
            vny = _mm256_blendv_pd(vny, _mm256_fmadd_pd(vds, vdy, vy), m_end);
            vnz = _mm256_blendv_pd(vnz, _mm256_fmadd_pd(vds, vdz, vz), m_end);
        }
        vdsend = _mm256_blendv_pd(vdsend, _mm256_sub_pd(vdsend, vds), m_act);

        const int dirx_bits = _mm256_movemask_pd(m_dir_x);
        const int diry_bits = _mm256_movemask_pd(m_dir_y);
        double nx_a[4], ny_a[4], nz_a[4];
        _mm256_storeu_pd(nx_a, vnx);
        _mm256_storeu_pd(ny_a, vny);
        _mm256_storeu_pd(nz_a, vnz);

        /* Determine neighbor / descend into finer child BEFORE vertex interpolation
         * (RADMC-3D interpolates on the finer subcell entry face when nxt < 0!). */
        int ic_nxt[4] = {0, 0, 0, 0};
        int desc_mask = 0;
        int pos_nudged = 0;
        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            if (end_bits & bit) { ic_nxt[k] = ic_a[k]; continue; }
            const int *info = leaf_info + (size_t)(ic_a[k] - 1) * 10;
            int idir, ilr, nxt;
            if (dirx_bits & bit) {
                idir = 1;
                if (dx_pos_bits & bit) { ilr = 1; nxt = info[5]; } else { ilr = 2; nxt = info[4]; }
            } else if (diry_bits & bit) {
                idir = 2;
                if (dy_pos_bits & bit) { ilr = 1; nxt = info[7]; } else { ilr = 2; nxt = info[6]; }
            } else {
                idir = 3;
                if (dz_pos_bits & bit) { ilr = 1; nxt = info[9]; } else { ilr = 2; nxt = info[8]; }
            }
            if (nxt >= 0) {
                ic_nxt[k] = nxt;
            } else {
                double xk = nx_a[k], yk = ny_a[k], zk = nz_a[k];
                ic_nxt[k] = amr_descend_flat(-nxt, idir, ilr, xdim, ydim, zdim, node_xc, node_child, &xk, &yk, &zk);
                desc_mask |= bit;
                if (xk != nx_a[k] || yk != ny_a[k] || zk != nz_a[k]) {
                    nx_a[k] = xk; ny_a[k] = yk; nz_a[k] = zk; pos_nudged = 1;
                }
            }
        }

        /* Bilinear (face) / trilinear (interior) vertex interpolation on finer AMR leaf */
        double ac_a[4] = {0.0, 0.0, 0.0, 0.0};
        double sc_a[4] = {0.0, 0.0, 0.0, 0.0};
        double jc_a[4] = {0.0, 0.0, 0.0, 0.0};
        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            const int use_nxt = (desc_mask & bit) != 0;
            const int ic_v = use_nxt ? ic_nxt[k] : ic_a[k];
            const int *cc = cell_corners + (size_t)(ic_v - 1) * 8;
            const double *b = use_nxt ? (leaf_bounds + (size_t)(ic_v - 1) * 6) : bp[k];
            double ac_v, sv_v;
            if (end_bits & bit) {
                const double ex = (nx_a[k] - b[0]) / (b[1] - b[0]), ex1 = 1.0 - ex;
                const double ey = (ny_a[k] - b[2]) / (b[3] - b[2]), ey1 = 1.0 - ey;
                const double ez = (nz_a[k] - b[4]) / (b[5] - b[4]), ez1 = 1.0 - ez;
                const double w0 = ex1*ez1*ey1, w1 = ex1*ez1*ey, w2 = ex1*ez*ey1, w3 = ex1*ez*ey;
                const double w4 = ex*ez1*ey1,  w5 = ex*ez1*ey,  w6 = ex*ez*ey1,  w7 = ex*ez*ey;
                /* Fortran amr_cell_corners(i,j,k) -> offset (i-1) + 2*(j-1) + 4*(k-1) */
                const int v0 = cc[0]-1, v1 = cc[2]-1, v2 = cc[4]-1, v3 = cc[6]-1;
                const int v4 = cc[1]-1, v5 = cc[3]-1, v6 = cc[5]-1, v7 = cc[7]-1;
                ac_v = w0*vanu[v0] + w1*vanu[v1] + w2*vanu[v2] + w3*vanu[v3]
                     + w4*vanu[v4] + w5*vanu[v5] + w6*vanu[v6] + w7*vanu[v7];
                sv_v = w0*vsnu[v0] + w1*vsnu[v1] + w2*vsnu[v2] + w3*vsnu[v3]
                     + w4*vsnu[v4] + w5*vsnu[v5] + w6*vsnu[v6] + w7*vsnu[v7];
            } else if (dirx_bits & bit) {
                const int fx = (((dx_pos_bits & bit) != 0) ^ use_nxt) ? 1 : 0;
                const double ey = (ny_a[k] - b[2]) / (b[3] - b[2]), ey1 = 1.0 - ey;
                const double ez = (nz_a[k] - b[4]) / (b[5] - b[4]), ez1 = 1.0 - ez;
                const double w1 = ez1*ey1, w2 = ez1*ey, w3 = ez*ey1, w4 = ez*ey;
                const int v1 = cc[fx+0]-1, v2 = cc[fx+2]-1, v3 = cc[fx+4]-1, v4 = cc[fx+6]-1;
                ac_v = w1*vanu[v1] + w2*vanu[v2] + w3*vanu[v3] + w4*vanu[v4];
                sv_v = w1*vsnu[v1] + w2*vsnu[v2] + w3*vsnu[v3] + w4*vsnu[v4];
            } else if (diry_bits & bit) {
                const int fy = (((dy_pos_bits & bit) != 0) ^ use_nxt) ? 2 : 0;
                const double ex = (nx_a[k] - b[0]) / (b[1] - b[0]), ex1 = 1.0 - ex;
                const double ez = (nz_a[k] - b[4]) / (b[5] - b[4]), ez1 = 1.0 - ez;
                const double w1 = ez1*ex1, w2 = ez1*ex, w3 = ez*ex1, w4 = ez*ex;
                const int v1 = cc[fy+0]-1, v2 = cc[fy+1]-1, v3 = cc[fy+4]-1, v4 = cc[fy+5]-1;
                ac_v = w1*vanu[v1] + w2*vanu[v2] + w3*vanu[v3] + w4*vanu[v4];
                sv_v = w1*vsnu[v1] + w2*vsnu[v2] + w3*vsnu[v3] + w4*vsnu[v4];
            } else {
                const int fz = (((dz_pos_bits & bit) != 0) ^ use_nxt) ? 4 : 0;
                const double ex = (nx_a[k] - b[0]) / (b[1] - b[0]), ex1 = 1.0 - ex;
                const double ey = (ny_a[k] - b[2]) / (b[3] - b[2]), ey1 = 1.0 - ey;
                const double w1 = ey1*ex1, w2 = ey1*ex, w3 = ey*ex1, w4 = ey*ex;
                const int v1 = cc[fz+0]-1, v2 = cc[fz+1]-1, v3 = cc[fz+2]-1, v4 = cc[fz+3]-1;
                ac_v = w1*vanu[v1] + w2*vanu[v2] + w3*vanu[v3] + w4*vanu[v4];
                sv_v = w1*vsnu[v1] + w2*vsnu[v2] + w3*vsnu[v3] + w4*vsnu[v4];
            }
            ac_a[k] = ac_v;
            if (interp_jnu) {
                jc_a[k] = sv_v;
                sc_a[k] = sv_v / (ac_v + 1.0e-99);
            } else {
                sc_a[k] = sv_v;
                jc_a[k] = sv_v * (ac_v + 1.0e-99);
            }
        }

        const __m256d vac = _mm256_loadu_pd(ac_a);
        const __m256d vsc = _mm256_loadu_pd(sc_a);
        const __m256d vjc = _mm256_loadu_pd(jc_a);
        const __m256d vhds = _mm256_and_pd(m_act, _mm256_mul_pd(vhalf, vds));
        const __m256d vint_new = rt2nd_step4_general(vint, vap, vac, vsp, vsc, vjp, vjc, vhds, interp_jnu);
        vint = _mm256_blendv_pd(vint, vint_new, m_act);
        vap  = _mm256_blendv_pd(vap, vac, m_act);
        vsp  = _mm256_blendv_pd(vsp, vsc, m_act);
        vjp  = _mm256_blendv_pd(vjp, vjc, m_act);

        for (int k = 0; k < 4; ++k) {
            const int bit = 1 << k;
            if (!(amask & bit)) continue;
            if (end_bits & bit) { status_out[k] = 6; amask &= ~bit; continue; }
            if (ic_nxt[k] == 0) { ic_a[k] = 0; status_out[k] = 2; amask &= ~bit; continue; }
            ic_a[k] = ic_nxt[k];
            if (do_celldxmin) {
                const int lvl = leaf_info[(size_t)(ic_a[k] - 1) * 10 + 3];
                if (lvl > deepest_lvl[k]) deepest_lvl[k] = lvl;
                if (abort_level >= 0 && lvl >= abort_level) {
                    status_out[k] = 5; amask &= ~bit;
                }
            }
        }

        if (pos_nudged) { vx = _mm256_loadu_pd(nx_a); vy = _mm256_loadu_pd(ny_a); vz = _mm256_loadu_pd(nz_a); }
        else            { vx = vnx; vy = vny; vz = vnz; }
        if (amask == 0) break;
        m_act = mask4_from_bits(amask);
    }

    _mm256_storeu_pd(rx, vx); _mm256_storeu_pd(ry, vy); _mm256_storeu_pd(rz, vz);
    _mm256_storeu_pd(dsend, vdsend); _mm256_storeu_pd(intens, vint);
    _mm256_storeu_pd(anu_p, vap); _mm256_storeu_pd(snu_p, vsp); _mm256_storeu_pd(jnu_p, vjp);
    for (int k = 0; k < 4; ++k) icell[k] = ic_a[k];
    return 0;
#else
    (void)xdim; (void)ydim; (void)zdim; (void)active_mask; (void)interp_jnu;
    (void)do_celldxmin; (void)abort_level; (void)leaf_bounds; (void)leaf_info;
    (void)node_xc; (void)node_child; (void)cell_corners; (void)vanu; (void)vsnu;
    (void)rx; (void)ry; (void)rz; (void)rdx; (void)rdy; (void)rdz;
    (void)invdx; (void)invdy; (void)invdz; (void)dsend; (void)intens;
    (void)anu_p; (void)snu_p; (void)jnu_p; (void)deepest_lvl; (void)icell;
    for (int k = 0; k < 4; ++k) if (active_mask & (1 << k)) status_out[k] = 4;
    return active_mask & 15;
#endif
}


/* ============================================================================
 * Step 4: Fused C/AVX2 full-ray multi-wavelength 2D regular spherical drivers
 *   1. radmc_cam_ray_1st_mlam_spher2d_avx2 (accelerates sed & mlam_img)
 *   2. radmc_cam_ray_2nd_mlam_spher2d_avx2 (accelerates sph_sed_2nd & sph_mlam_2nd)
 *
 * Return codes:
 *   0 : hit safety step cap while still inside grid (Fortran continues)
 *   2 : exited outer radial boundary (arrived)
 *   3 : entered central cavity / polar cone vacuum (Fortran jumps vacuum & re-enters)
 *   5 : early-aborted on subpixel celldxmin threshold
 *   6 : arrived at ray_dsend
 * ============================================================================ */

static inline int step1_spher2d_geom(
    double rx, double ry, double rz,
    double rdx, double rdy, double rdz,
    double dxy2, double dz2,
    int ix, int iy,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    int has_maxda, double maxda_val, double dsend,
    double *cross_ds_out, int *is_eq_out, int *hit_end_out)
{
    const double xy2   = rx * rx + ry * ry;
    const double z2    = rz * rz;
    const double r02   = xy2 + z2;
    const double xydot = rx * rdx + ry * rdy;
    const double zdz   = rz * rdz;
    const double x0dot = xydot + zdz;
    const double base  = x0dot * x0dot - r02;

    double cross_ds;
    int icr;
    const double det_in = base + rsq[ix - 1];
    if (x0dot < 0.0 && det_in > 0.0) {
        cross_ds = -x0dot - sqrt(det_in);
        if (cross_ds < 0.0) cross_ds = 0.0;
        icr = 1;
    } else {
        const double det_out = base + rsq[ix];
        cross_ds = (det_out > 0.0) ? (-x0dot + sqrt(det_out)) : (-x0dot);
        if (cross_ds < 0.0) cross_ds = 0.0;
        icr = 2;
    }

    const double *thp = th + (size_t)(iy - 1) * 4;
    const double st2_1 = thp[0], ct2_1 = thp[1], st2_2 = thp[2], ct2_2 = thp[3];
    const int tq = topq[iy - 1];

    if (ct2_2 == 0.0 && rdz != 0.0) {
        const double ds_eq = -rz / rdz;
        if (ds_eq > 0.0 && ds_eq < cross_ds) {
            cross_ds = ds_eq;
            icr = (rz < 0.0) ? 3 : 4;
        }
    }

    if (st2_1 > 0.0) {
        const double pa  = ct2_1 * dxy2  - st2_1 * dz2;
        const double hb  = ct2_1 * xydot - st2_1 * zdz;
        const double pc  = ct2_1 * xy2   - st2_1 * z2;
        const double det = hb * hb - pa * pc;
        if (det > 1.e-14 * ct2_1 * xy2 * (pa > 0.0 ? pa : 0.0)) {
            if (hb < 0.0 && pc > 0.0) {
                if (cross_ds >= 1.0e50 || (cross_ds * hb + pc) < 0.0 ||
                    ((pa * cross_ds + 2.0 * hb) * cross_ds + pc) <= 0.0) {
                    const double ds1 = pc / (sqrt(det) - hb);
                    if (ds1 < cross_ds) { cross_ds = ds1; icr = tq ? 3 : 4; }
                }
            } else if (hb >= 0.0 && pa < 0.0) {
                if (cross_ds >= 1.0e50 || (-pa * cross_ds - hb) > 0.0 &&
                    ((pa * cross_ds + 2.0 * hb) * cross_ds + pc) <= 0.0) {
                    const double ds1 = -(hb + sqrt(det)) / pa;
                    if (ds1 < cross_ds) { cross_ds = ds1; icr = tq ? 3 : 4; }
                }
            }
        }
    }

    if (ct2_2 != 0.0) {
        const double pa  = ct2_2 * dxy2  - st2_2 * dz2;
        const double hb  = ct2_2 * xydot - st2_2 * zdz;
        const double pc  = ct2_2 * xy2   - st2_2 * z2;
        const double det = hb * hb - pa * pc;
        if (det > 0.0) {
            if (hb > 0.0 && pc < 0.0) {
                if (cross_ds >= 1.0e50 || (-pc - cross_ds * hb) < 0.0 ||
                    ((pa * cross_ds + 2.0 * hb) * cross_ds + pc) >= 0.0) {
                    const double ds2 = -pc / (hb + sqrt(det));
                    if (ds2 < cross_ds) { cross_ds = ds2; icr = tq ? 4 : 3; }
                }
            } else if (hb <= 0.0 && pa > 0.0) {
                if (cross_ds >= 1.0e50 || (pa * cross_ds + hb) > 0.0 &&
                    ((pa * cross_ds + 2.0 * hb) * cross_ds + pc) >= 0.0) {
                    const double ds2 = (sqrt(det) - hb) / pa;
                    if (ds2 < cross_ds) { cross_ds = ds2; icr = tq ? 4 : 3; }
                }
            }
        }
    }

    if (has_maxda) {
        double cross2 = r02 - x0dot * x0dot;
        if (cross2 < 0.0) cross2 = 0.0;
        const double mr02 = maxda_val * r02;
        const double cds2 = cross2 * cross_ds * cross_ds;
        if (cds2 > mr02 * mr02) {
            const double r0  = sqrt(r02);
            const double rhs = maxda_val * r0 * (r0 + cross_ds);
            if (cds2 > rhs * rhs) {
                cross_ds = rhs / sqrt(cross2);
                icr = 0;
            }
        }
    }

    int hit_end = 0;
    if (__builtin_expect(cross_ds > dsend, 0)) {
        cross_ds = dsend;
        icr = 0;
        hit_end = 1;
    }

    *cross_ds_out = cross_ds;
    *is_eq_out    = (ct2_2 == 0.0) && (icr == (tq ? 4 : 3));
    *hit_end_out  = hit_end;
    return icr;
}

int radmc_cam_ray_1st_mlam_spher2d_avx2(
    int nx, int ny, int nf, int mirror_eq, int do_celldxmin,
    double refine_thresh, double refine_crit, double rin2, double cav_dx,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    const double * __restrict sph_rc,
    const double * __restrict sph_dumr,
    const double * __restrict sph_tht,
    const double * __restrict sph_thp,
    const double * __restrict alp,
    const double * __restrict alpmax,
    const double * __restrict src,
    double * __restrict rx_p, double * __restrict ry_p, double * __restrict rz_p,
    double rdx, double rdy, double * __restrict rdz_p,
    double dxy2, double dz2,
    double * __restrict dsend_p,
    double * __restrict celldxmin_p,
    int * __restrict ix_p, int * __restrict iy_p, int * __restrict icell_p,
    double * __restrict intens)
{
    const double margin_small = 5.0e-12;
    double rx = *rx_p, ry = *ry_p, rz = *rz_p, rdz = *rdz_p;
    double dsend = *dsend_p, cdx = *celldxmin_p;
    int ix = *ix_p, iy = *iy_p, ic = *icell_p;
    const double az = fabs(rdz), onemaz = 1.0 - az;

    for (int step = 0; step < 100000; ++step) {
        double cross_ds;
        int is_eq, hit_end;
        const int icr = step1_spher2d_geom(
            rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, ix, iy, rsq, th, topq,
            0, 0.0, dsend, &cross_ds, &is_eq, &hit_end);

        double nx_v = rx + cross_ds * rdx;
        double ny_v = ry + cross_ds * rdy;
        double nz_v = rz + cross_ds * rdz;
        dsend -= cross_ds;

        const int tq = topq[iy - 1];
        if (icr != 0) {
            if (tq) { if (nz_v < 0.0) nz_v = 0.0; }
            else    { if (nz_v > 0.0) nz_v = 0.0; }
            if (is_eq) {
                nz_v = 0.0;
                if (mirror_eq) rdz = fabs(rdz);
            }
        }

        int ix_n = ix, iy_n = iy, ic_n = ic, status = 0;
        if (hit_end) {
            status = 6;
        } else if (icr == 1) {
            if (ix > 1) { ix_n = ix - 1; ic_n = ic - 1; }
            else {
                const double d = 1.0 - margin_small;
                nx_v *= d; ny_v *= d; nz_v *= d;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 3;
            }
        } else if (icr == 2) {
            if (ix < nx) { ix_n = ix + 1; ic_n = ic + 1; }
            else {
                const double d = 1.0 + margin_small;
                nx_v *= d; ny_v *= d; nz_v *= d;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 2;
            }
        } else if (icr == 3) {
            if (iy > 1) { iy_n = iy - 1; ic_n = ic - nx; }
            else {
                const double rc = sqrt(nx_v * nx_v + ny_v * ny_v);
                const double d  = margin_small * nz_v / rc;
                nx_v -= nx_v * d; ny_v -= ny_v * d; nz_v += margin_small * rc;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 3;
            }
        } else if (icr == 4) {
            if (is_eq && mirror_eq) { /* stay in same cell */ }
            else if (iy < ny) { iy_n = iy + 1; ic_n = ic + nx; }
            else {
                const double rc = sqrt(nx_v * nx_v + ny_v * ny_v);
                const double d  = margin_small * nz_v / rc;
                nx_v += nx_v * d; ny_v += ny_v * d; nz_v -= margin_small * rc;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 3;
            }
        }

        if (do_celldxmin) {
            if (ic_n > 0) {
                const double r_c  = sqrt(nx_v * nx_v + ny_v * ny_v + nz_v * nz_v);
                const double proj = fabs(rdx * nx_v + rdy * ny_v + rdz * nz_v) / r_c;
                const double dumt = sph_rc[ix_n - 1] * sph_tht[iy_n - 1];
                const double dump = sph_rc[ix_n - 1] * sph_thp[iy_n - 1];
                const double mix  = (az * dumt + onemaz * dump) * proj;
                double dmin = (dumt < dump) ? dumt : dump;
                if (mix < dmin) dmin = mix;
                if (sph_dumr[ix_n - 1] > dmin) dmin = sph_dumr[ix_n - 1];
                if (dmin < cdx) cdx = dmin;
            } else {
                const double dotp = rdx * nx_v + rdy * ny_v + rdz * nz_v;
                const double bx = nx_v - dotp * rdx, by = ny_v - dotp * rdy, bz = nz_v - dotp * rdz;
                if (bx * bx + by * by + bz * bz <= rin2 && cav_dx < cdx) cdx = cav_dx;
            }
            if (refine_thresh > 0.0 && refine_thresh > cdx * refine_crit) {
                *rx_p = nx_v; *ry_p = ny_v; *rz_p = nz_v; *rdz_p = rdz;
                *dsend_p = dsend; *celldxmin_p = cdx;
                *ix_p = ix_n; *iy_p = iy_n; *icell_p = ic_n;
                return 5;
            }
        }

        const double xp_max = alpmax[ic - 1] * cross_ds;
        if (xp_max > 0.0) {
            const size_t off = (size_t)(ic - 1) * (size_t)nf;
            rt1st_cached_core_avx2(nf, cross_ds, xp_max, alp + off, src + off, intens);
        }

        rx = nx_v; ry = ny_v; rz = nz_v;
        ix = ix_n; iy = iy_n; ic = ic_n;
        if (status != 0) {
            *rx_p = rx; *ry_p = ry; *rz_p = rz; *rdz_p = rdz;
            *dsend_p = dsend; *celldxmin_p = cdx;
            *ix_p = ix; *iy_p = iy; *icell_p = ic;
            return status;
        }
    }

    *rx_p = rx; *ry_p = ry; *rz_p = rz; *rdz_p = rdz;
    *dsend_p = dsend; *celldxmin_p = cdx;
    *ix_p = ix; *iy_p = iy; *icell_p = ic;
    return 0;
}


int radmc_cam_ray_2nd_mlam_spher2d_avx2(
    int nx, int ny, int nf, int mirror_eq, int interp_jnu, int do_celldxmin,
    int no_jnu_when_alp0,
    double maxda_val, double refine_thresh, double refine_crit, double rin2, double cav_dx,
    const double * __restrict rsq,
    const double * __restrict th,
    const int * __restrict topq,
    const double * __restrict xi_x,
    const double * __restrict invdxi_x,
    const double * __restrict xi_y,
    const double * __restrict invdxi_y,
    const double * __restrict sph_rc,
    const double * __restrict sph_dumr,
    const double * __restrict sph_tht,
    const double * __restrict sph_thp,
    const double * __restrict vanu,
    const double * __restrict vsnu,
    const double * __restrict vanumax,
    double * __restrict rx_p, double * __restrict ry_p, double * __restrict rz_p,
    double rdx, double rdy, double * __restrict rdz_p,
    double dxy2, double dz2,
    double * __restrict dsend_p,
    double * __restrict celldxmin_p,
    double * __restrict anu_prev_io, double * __restrict snu_prev_io, double * __restrict jnu_prev_io,
    double * __restrict amax_prev_p,
    int * __restrict ix_p, int * __restrict iy_p, int * __restrict icell_p,
    double * __restrict intens)
{
    const double margin_small = 5.0e-12;
    const double pihalf       = 1.57079632679489661923132169163975144;
    const int has_maxda       = (maxda_val > 0.0);
    const int nnx             = nx + 1;

    double rx = *rx_p, ry = *ry_p, rz = *rz_p, rdz = *rdz_p;
    double dsend = *dsend_p, cdx = *celldxmin_p;
    double amax_p = *amax_prev_p;
    int ix = *ix_p, iy = *iy_p, ic = *icell_p;
    const double az = fabs(rdz), onemaz = 1.0 - az;

    /* 32-byte aligned L1-hot stack ping-pong buffers (heap fallback only if nf > 128) */
    double a_stk[2][128] __attribute__((aligned(32)));
    double s_stk[2][128] __attribute__((aligned(32)));
    double j_stk[2][128] __attribute__((aligned(32)));
    double *a_heap = NULL;
    double *ap, *ac, *sp, *sc, *jp, *jc;
    if (nf <= 128) {
        ap = a_stk[0]; ac = a_stk[1];
        sp = s_stk[0]; sc = s_stk[1];
        jp = j_stk[0]; jc = j_stk[1];
    } else {
        a_heap = (double *)malloc((size_t)nf * 6 * sizeof(double));
        if (!a_heap) return 0;
        ap = a_heap + (size_t)nf * 0; ac = a_heap + (size_t)nf * 1;
        sp = a_heap + (size_t)nf * 2; sc = a_heap + (size_t)nf * 3;
        jp = a_heap + (size_t)nf * 4; jc = a_heap + (size_t)nf * 5;
    }
    for (int k = 0; k < nf; ++k) { ap[k] = anu_prev_io[k]; sp[k] = snu_prev_io[k]; }
    if (interp_jnu) {
        for (int k = 0; k < nf; ++k) jp[k] = jnu_prev_io[k];
    }

    int ret_status = 0;
    for (int step = 0; step < 100000; ++step) {
        double cross_ds;
        int is_eq, hit_end;
        const int icr = step1_spher2d_geom(
            rx, ry, rz, rdx, rdy, rdz, dxy2, dz2, ix, iy, rsq, th, topq,
            has_maxda, maxda_val, dsend, &cross_ds, &is_eq, &hit_end);

        double nx_v = rx + cross_ds * rdx;
        double ny_v = ry + cross_ds * rdy;
        double nz_v = rz + cross_ds * rdz;
        dsend -= cross_ds;

        const int tq = topq[iy - 1];
        if (icr != 0) {
            if (tq) { if (nz_v < 0.0) nz_v = 0.0; }
            else    { if (nz_v > 0.0) nz_v = 0.0; }
            if (is_eq) {
                nz_v = 0.0;
                if (mirror_eq) rdz = fabs(rdz);
            }
        }

        const double r_pre = sqrt(nx_v * nx_v + ny_v * ny_v + nz_v * nz_v);
        const double z_pre = nz_v;

        int ix_n = ix, iy_n = iy, ic_n = ic, status = 0;
        int nudged = 0;
        if (hit_end) {
            status = 6;
        } else if (icr == 0) {
            /* hitmaxphi: stay in current cell */
        } else if (icr == 1) {
            if (ix > 1) { ix_n = ix - 1; ic_n = ic - 1; }
            else {
                const double d = 1.0 - margin_small;
                nx_v *= d; ny_v *= d; nz_v *= d; nudged = 1;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 3;
            }
        } else if (icr == 2) {
            if (ix < nx) { ix_n = ix + 1; ic_n = ic + 1; }
            else {
                const double d = 1.0 + margin_small;
                nx_v *= d; ny_v *= d; nz_v *= d; nudged = 1;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 2;
            }
        } else if (icr == 3) {
            if (iy > 1) { iy_n = iy - 1; ic_n = ic - nx; }
            else {
                const double rc = sqrt(nx_v * nx_v + ny_v * ny_v);
                const double d  = margin_small * nz_v / rc;
                nx_v -= nx_v * d; ny_v -= ny_v * d; nz_v += margin_small * rc; nudged = 1;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 3;
            }
        } else { /* icr == 4 */
            if (is_eq && mirror_eq) { /* stay */ }
            else if (iy < ny) { iy_n = iy + 1; ic_n = ic + nx; }
            else {
                const double rc = sqrt(nx_v * nx_v + ny_v * ny_v);
                const double d  = margin_small * nz_v / rc;
                nx_v += nx_v * d; ny_v += ny_v * d; nz_v -= margin_small * rc; nudged = 1;
                ix_n = -1; iy_n = -1; ic_n = 0; status = 3;
            }
        }

        if (do_celldxmin) {
            if (ic_n > 0) {
                const double r_c  = nudged ? sqrt(nx_v * nx_v + ny_v * ny_v + nz_v * nz_v) : r_pre;
                const double proj = fabs(rdx * nx_v + rdy * ny_v + rdz * nz_v) / r_c;
                const double dumt = sph_rc[ix_n - 1] * sph_tht[iy_n - 1];
                const double dump = sph_rc[ix_n - 1] * sph_thp[iy_n - 1];
                const double mix  = (az * dumt + onemaz * dump) * proj;
                double dmin = (dumt < dump) ? dumt : dump;
                if (mix < dmin) dmin = mix;
                if (sph_dumr[ix_n - 1] > dmin) dmin = sph_dumr[ix_n - 1];
                if (dmin < cdx) cdx = dmin;
            } else {
                const double dotp = rdx * nx_v + rdy * ny_v + rdz * nz_v;
                const double bx = nx_v - dotp * rdx, by = ny_v - dotp * rdy, bz = nz_v - dotp * rdz;
                if (bx * bx + by * by + bz * bz <= rin2 && cav_dx < cdx) cdx = cav_dx;
            }
            if (refine_thresh > 0.0 && refine_thresh > cdx * refine_crit) {
                rx = nx_v; ry = ny_v; rz = nz_v; ix = ix_n; iy = iy_n; ic = ic_n;
                ret_status = 5;
                break;
            }
        }

        /* 2nd-order vertex interpolation + multi-wavelength RT on CURRENT cell (ix, iy) */
        const double half_ds = 0.5 * cross_ds;
        if (__builtin_expect(icr != 0, 1)) {
            int iv1, iv2;
            if (icr <= 2) {
                iv1 = (ix + (icr - 1) - 1) + (iy - 1) * nnx;
                iv2 = iv1 + nnx;
            } else {
                iv1 = (ix - 1) + (iy - 1 + (icr - 3)) * nnx;
                iv2 = iv1 + 1;
            }
            const double am1 = vanumax[iv1], am2 = vanumax[iv2];
            if (no_jnu_when_alp0 && amax_p == 0.0 && am1 == 0.0 && am2 == 0.0) {
                /* Both endpoints identically zero: ap/sp/jp already zero, intens unchanged */
            } else {
                double w2;
                if (icr <= 2) {
                    double th_v;
                    if (z_pre == 0.0) th_v = pihalf;
                    else {
                        double ct = z_pre / (r_pre + 1.0e-199);
                        if (ct > 1.0) ct = 1.0; else if (ct < -1.0) ct = -1.0;
                        th_v = acos(ct);
                    }
                    w2 = (th_v - xi_y[iy - 1]) * invdxi_y[iy - 1];
                } else {
                    w2 = (r_pre - xi_x[ix - 1]) * invdxi_x[ix - 1];
                }
                const double w1 = 1.0 - w2;
                const double amax_c = fabs(w1) * am1 + fabs(w2) * am2;
                const double dtau_max_seg = (amax_p + amax_c) * half_ds;
                const size_t o1 = (size_t)iv1 * (size_t)nf;
                const size_t o2 = (size_t)iv2 * (size_t)nf;
                if (!interp_jnu && dtau_max_seg == 0.0) {
                    for (int k = 0; k < nf; ++k) {
                        sc[k] = w1 * vsnu[o1 + k] + w2 * vsnu[o2 + k];
                        ac[k] = 0.0;
                    }
                } else {
                    rt2nd_fused2v_core_avx2(nf, interp_jnu, half_ds, dtau_max_seg, w1, w2,
                        vsnu + o1, vsnu + o2, vanu + o1, vanu + o2,
                        sp, ap, jp, sc, ac, jc, intens);
                }
                double *t;
                t = ap; ap = ac; ac = t;
                t = sp; sp = sc; sc = t;
                t = jp; jp = jc; jc = t;
                amax_p = amax_c;
            }
        } else { /* icr == 0: hitmaxphi or dsend interior */
            const int iv1 = (ix - 1) + (iy - 1) * nnx;
            const int iv2 = iv1 + nnx;
            const int iv3 = iv1 + 1;
            const int iv4 = iv2 + 1;
            const double am1 = vanumax[iv1], am2 = vanumax[iv2];
            const double am3 = vanumax[iv3], am4 = vanumax[iv4];
            if (no_jnu_when_alp0 && amax_p == 0.0 && am1 == 0.0 && am2 == 0.0 && am3 == 0.0 && am4 == 0.0) {
                /* All 4 corners + prev identically zero */
            } else {
                const double ex  = (r_pre - xi_x[ix - 1]) * invdxi_x[ix - 1];
                const double ex1 = 1.0 - ex;
                double th_v;
                if (z_pre == 0.0) th_v = pihalf;
                else {
                    double ct = z_pre / (r_pre + 1.0e-199);
                    if (ct > 1.0) ct = 1.0; else if (ct < -1.0) ct = -1.0;
                    th_v = acos(ct);
                }
                const double ey  = (th_v - xi_y[iy - 1]) * invdxi_y[iy - 1];
                const double ey1 = 1.0 - ey;
                const double w1 = ex1 * ey1, w2 = ex1 * ey, w3 = ex * ey1, w4 = ex * ey;
                const double amax_c = fabs(w1) * am1 + fabs(w2) * am2 + fabs(w3) * am3 + fabs(w4) * am4;
                const double dtau_max_seg = (amax_p + amax_c) * half_ds;
                const size_t o1 = (size_t)iv1 * (size_t)nf;
                const size_t o2 = (size_t)iv2 * (size_t)nf;
                const size_t o3 = (size_t)iv3 * (size_t)nf;
                const size_t o4 = (size_t)iv4 * (size_t)nf;
                if (!interp_jnu && dtau_max_seg == 0.0) {
                    for (int k = 0; k < nf; ++k) {
                        sc[k] = w1 * vsnu[o1 + k] + w2 * vsnu[o2 + k] + w3 * vsnu[o3 + k] + w4 * vsnu[o4 + k];
                        ac[k] = 0.0;
                    }
                } else {
                    radmc_rt2nd_fused4v_avx2(nf, interp_jnu, half_ds, dtau_max_seg, w1, w2, w3, w4,
                        vsnu + o1, vsnu + o2, vsnu + o3, vsnu + o4,
                        vanu + o1, vanu + o2, vanu + o3, vanu + o4,
                        sp, ap, jp, sc, ac, jc, intens);
                }
                double *t;
                t = ap; ap = ac; ac = t;
                t = sp; sp = sc; sc = t;
                t = jp; jp = jc; jc = t;
                amax_p = amax_c;
            }
        }

        rx = nx_v; ry = ny_v; rz = nz_v;
        ix = ix_n; iy = iy_n; ic = ic_n;
        if (status != 0) {
            ret_status = status;
            break;
        }
    }

    if (ret_status == 0) {
        /* Hit 100k step cap while still in-grid: copy curr state back for Fortran continuation */
        for (int k = 0; k < nf; ++k) { anu_prev_io[k] = ap[k]; snu_prev_io[k] = sp[k]; }
        if (interp_jnu) {
            for (int k = 0; k < nf; ++k) jnu_prev_io[k] = jp[k];
        }
    }
    if (a_heap) free(a_heap);

    *rx_p = rx; *ry_p = ry; *rz_p = rz; *rdz_p = rdz;
    *dsend_p = dsend; *celldxmin_p = cdx; *amax_prev_p = amax_p;
    *ix_p = ix; *iy_p = iy; *icell_p = ic;
    return ret_status;
}


/* ============================================================================
 * Step 5A: Inlined AVX2 Gaussian Line Profile & Doppler-Catching RT Kernels
 *   1. radmc_lines_gauss_accum_avx2  (replaces libmvec exp(-x^2) in lines_module)
 *   2. radmc_rt2nd_doppcatch_nojump_avx2 (replaces libmvec exp in no-jump RT)
 * ============================================================================ */

void radmc_lines_gauss_accum_avx2(
    int nf, int is_first,
    double nu0, double nu0_shift, double alpha,
    double alp_fac, double j_fac,
    const double * __restrict freqs,
    double * __restrict anu_m,
    double * __restrict jnu_m)
{
    int k = 0;
#if RADMC_AVX2
    const __m256d vnu0   = _mm256_set1_pd(nu0);
    const __m256d vshift = _mm256_set1_pd(nu0_shift);
    const __m256d valpha = _mm256_set1_pd(alpha);
    const __m256d valpf  = _mm256_set1_pd(alp_fac);
    const __m256d vjf    = _mm256_set1_pd(j_fac);
    const __m256d v709   = _mm256_set1_pd(709.0);
    const __m256d vzero  = _mm256_setzero_pd();

    if (is_first) {
        for (; k + 4 <= nf; k += 4) {
            const __m256d dnu = _mm256_sub_pd(_mm256_sub_pd(_mm256_loadu_pd(freqs + k), vnu0), vshift);
            const __m256d x   = _mm256_mul_pd(valpha, dnu);
            const __m256d x2  = _mm256_mul_pd(x, x);
            if (_mm256_movemask_pd(_mm256_cmp_pd(x2, v709, _CMP_LT_OQ)) == 0) {
                _mm256_storeu_pd(anu_m + k, vzero);
                _mm256_storeu_pd(jnu_m + k, vzero);
            } else {
                const __m256d e = exp_neg_avx2_pd(x2);
                _mm256_storeu_pd(anu_m + k, _mm256_mul_pd(valpf, e));
                _mm256_storeu_pd(jnu_m + k, _mm256_mul_pd(vjf, e));
            }
        }
    } else {
        for (; k + 4 <= nf; k += 4) {
            const __m256d dnu = _mm256_sub_pd(_mm256_sub_pd(_mm256_loadu_pd(freqs + k), vnu0), vshift);
            const __m256d x   = _mm256_mul_pd(valpha, dnu);
            const __m256d x2  = _mm256_mul_pd(x, x);
            if (_mm256_movemask_pd(_mm256_cmp_pd(x2, v709, _CMP_LT_OQ)) != 0) {
                const __m256d e = exp_neg_avx2_pd(x2);
                _mm256_storeu_pd(anu_m + k, _mm256_fmadd_pd(valpf, e, _mm256_loadu_pd(anu_m + k)));
                _mm256_storeu_pd(jnu_m + k, _mm256_fmadd_pd(vjf,   e, _mm256_loadu_pd(jnu_m + k)));
            }
        }
    }
    if (k < nf) {
        const int rem = nf - k;
        double x2_t[4] = {1000.0, 1000.0, 1000.0, 1000.0};
        int any_lt = 0;
        for (int r = 0; r < rem; ++r) {
            const double dnu = (freqs[k + r] - nu0) - nu0_shift;
            const double x   = alpha * dnu;
            const double x2  = x * x;
            x2_t[r] = x2;
            if (x2 < 709.0) any_lt = 1;
        }
        if (any_lt) {
            double e_t[4];
            _mm256_storeu_pd(e_t, exp_neg_avx2_pd(_mm256_loadu_pd(x2_t)));
            if (is_first) {
                for (int r = 0; r < rem; ++r) {
                    anu_m[k + r] = alp_fac * e_t[r];
                    jnu_m[k + r] = j_fac * e_t[r];
                }
            } else {
                for (int r = 0; r < rem; ++r) {
                    anu_m[k + r] += alp_fac * e_t[r];
                    jnu_m[k + r] += j_fac * e_t[r];
                }
            }
        } else if (is_first) {
            for (int r = 0; r < rem; ++r) {
                anu_m[k + r] = 0.0;
                jnu_m[k + r] = 0.0;
            }
        }
        return;
    }
#endif
    for (; k < nf; ++k) {
        const double dnu = (freqs[k] - nu0) - nu0_shift;
        const double x   = alpha * dnu;
        const double x2  = x * x;
        const double e   = (x2 < 745.0) ? exp(-x2) : 0.0;
        if (is_first) {
            anu_m[k] = alp_fac * e;
            jnu_m[k] = j_fac * e;
        } else if (e != 0.0) {
            anu_m[k] += alp_fac * e;
            jnu_m[k] += j_fac * e;
        }
    }
}

void radmc_rt2nd_doppcatch_nojump_avx2(
    int nf, double half_ds,
    const double * __restrict anu_p, const double * __restrict anu_c,
    const double * __restrict jnu_p, const double * __restrict jnu_c,
    const double * __restrict ln_anu_p, const double * __restrict ln_anu_c,
    const double * __restrict ln_jnu_p, const double * __restrict ln_jnu_c,
    double * __restrict intens)
{
    int k = 0;
#if RADMC_AVX2
    const __m256d vhds  = _mm256_set1_pd(half_ds);
    const __m256d vone  = _mm256_set1_pd(1.0);
    const __m256d v1e_9 = _mm256_set1_pd(1.0e-9);
    const __m256d veps  = _mm256_set1_pd(1.0e-99);

    for (; k + 4 <= nf; k += 4) {
        const __m256d ap   = _mm256_add_pd(_mm256_loadu_pd(anu_p + k), _mm256_loadu_pd(ln_anu_p + k));
        const __m256d ac   = _mm256_add_pd(_mm256_loadu_pd(anu_c + k), _mm256_loadu_pd(ln_anu_c + k));
        const __m256d jp   = _mm256_add_pd(_mm256_loadu_pd(jnu_p + k), _mm256_loadu_pd(ln_jnu_p + k));
        const __m256d jc   = _mm256_add_pd(_mm256_loadu_pd(jnu_c + k), _mm256_loadu_pd(ln_jnu_c + k));
        const __m256d dtau = _mm256_mul_pd(_mm256_add_pd(ap, ac), vhds);
        const __m256d in   = _mm256_loadu_pd(intens + k);
        if (_mm256_movemask_pd(_mm256_cmp_pd(dtau, v1e_9, _CMP_GT_OQ)) == 0) {
            const __m256d tmax = _mm256_mul_pd(_mm256_add_pd(jp, jc), vhds);
            _mm256_storeu_pd(intens + k, _mm256_fmadd_pd(_mm256_sub_pd(vone, dtau), in, tmax));
        } else {
            const __m256d sp = _mm256_div_pd(jp, _mm256_add_pd(ap, veps));
            const __m256d sc = _mm256_div_pd(jc, _mm256_add_pd(ac, veps));
            _mm256_storeu_pd(intens + k, rt2nd_step4_general(in, ap, ac, sp, sc, jp, jc, vhds, 1));
        }
    }
    if (k < nf) {
        const int rem = nf - k;
        double ap_t[4] = {0,0,0,0}, ac_t[4] = {0,0,0,0};
        double jp_t[4] = {0,0,0,0}, jc_t[4] = {0,0,0,0};
        double sp_t[4] = {0,0,0,0}, sc_t[4] = {0,0,0,0}, in_t[4] = {0,0,0,0};
        for (int r = 0; r < rem; ++r) {
            const int idx = k + r;
            const double apv = anu_p[idx] + ln_anu_p[idx];
            const double acv = anu_c[idx] + ln_anu_c[idx];
            const double jpv = jnu_p[idx] + ln_jnu_p[idx];
            const double jcv = jnu_c[idx] + ln_jnu_c[idx];
            ap_t[r] = apv; ac_t[r] = acv; jp_t[r] = jpv; jc_t[r] = jcv;
            sp_t[r] = jpv / (apv + 1.0e-99);
            sc_t[r] = jcv / (acv + 1.0e-99);
            in_t[r] = intens[idx];
        }
        const __m256d res = rt2nd_step4_general(
            _mm256_loadu_pd(in_t), _mm256_loadu_pd(ap_t), _mm256_loadu_pd(ac_t),
            _mm256_loadu_pd(sp_t), _mm256_loadu_pd(sc_t), _mm256_loadu_pd(jp_t),
            _mm256_loadu_pd(jc_t), vhds, 1);
        _mm256_storeu_pd(in_t, res);
        for (int r = 0; r < rem; ++r) intens[k + r] = in_t[r];
        return;
    }
#endif
    for (; k < nf; ++k) {
        const double ap = anu_p[k] + ln_anu_p[k];
        const double ac = anu_c[k] + ln_anu_c[k];
        const double jp = jnu_p[k] + ln_jnu_p[k];
        const double jc = jnu_c[k] + ln_jnu_c[k];
        const double sp = jp / (ap + 1.0e-99);
        const double sc = jc / (ac + 1.0e-99);
        intens[k] = rt2nd_step1_scalar(intens[k], ap, ac, sp, sc, jp, jc, half_ds, 1);
    }
}


/* ============================================================================
 * Step 5B: 4-Cell Batched AVX2 LVG & OptThin Statistical-Equilibrium Solver
 *
 * Exploits the M-matrix theorem for statistical equilibrium:
 *   Eliminating ground state p_1 via z_j = p_{j+1} / p_1 (j = 0..m-1, m = nlev-1)
 *   yields (-B) z = c, where (-B) is an m x m column-diagonally dominant M-matrix
 *   (positive diagonals, non-positive off-diagonals, non-negative column sums)
 *   and c >= 0. By the M-matrix Schur-complement theorem, Gaussian elimination
 *   without pivoting is unconditionally stable with strictly positive pivots
 *   u_{kk} > 0 and zero pivot growth.
 *
 * Packs 4 independent grid cells into the 4 lanes of each __m256d (100% SIMD
 * utilization across all k = 0..m-1, 4-row register-blocked unit-stride FMA).
 * Any cell encountering a singular/disconnected pivot, out-of-range temperature,
 * underflowing Boltzmann factor, negative population, or non-convergence sets its
 * bit in the returned fallback_mask for exact scalar Fortran fallback.
 * ============================================================================ */

#if RADMC_AVX2
static inline int mmat_solve4_avx2(int m, double * __restrict A,
                                   double * __restrict rhs,
                                   double * __restrict invd,
                                   int amask)
{
    const __m256d vone = _mm256_set1_pd(1.0);
    const __m256d vtny = _mm256_set1_pd(1.0e-300);
    const size_t stride = (size_t)m * 4;
    int bad_mask = 0;

    int k = 0;
    /* Rank-2 x 4-row register-blocked elimination: halves L1 load/store traffic */
    for (; k + 2 <= m; k += 2) {
        double * __restrict rk0 = A + (size_t)(k + 0) * stride;
        double * __restrict rk1 = A + (size_t)(k + 1) * stride;
        const size_t ok0 = (size_t)(k + 0) * 4;
        const size_t ok1 = (size_t)(k + 1) * 4;

        /* Step k: pivot check + eliminate row k+1 using row k */
        const __m256d piv0 = _mm256_load_pd(rk0 + ok0);
        const __m256d okm0 = _mm256_cmp_pd(piv0, vtny, _CMP_GT_OQ);
        const int okb0     = _mm256_movemask_pd(okm0);
        if (__builtin_expect((okb0 & amask) != amask, 0)) {
            bad_mask |= (amask & ~okb0);
            amask &= okb0;
            if (amask == 0) return bad_mask;
        }
        const __m256d inv_p0 = _mm256_div_pd(vone, _mm256_blendv_pd(vone, piv0, okm0));
        _mm256_store_pd(invd + ok0, inv_p0);
        const __m256d rhsk0 = _mm256_load_pd(rhs + ok0);

        const __m256d l10 = _mm256_mul_pd(_mm256_load_pd(rk1 + ok0), inv_p0);
        const __m256d rhsk1 = _mm256_fnmadd_pd(l10, rhsk0, _mm256_load_pd(rhs + ok1));
        _mm256_store_pd(rhs + ok1, rhsk1);
        for (int j = k + 1; j < m; ++j) {
            const size_t oj = (size_t)j * 4;
            _mm256_store_pd(rk1 + oj, _mm256_fnmadd_pd(l10, _mm256_load_pd(rk0 + oj), _mm256_load_pd(rk1 + oj)));
        }

        /* Step k+1: pivot check on updated row k+1 */
        const __m256d piv1 = _mm256_load_pd(rk1 + ok1);
        const __m256d okm1 = _mm256_cmp_pd(piv1, vtny, _CMP_GT_OQ);
        const int okb1     = _mm256_movemask_pd(okm1);
        if (__builtin_expect((okb1 & amask) != amask, 0)) {
            bad_mask |= (amask & ~okb1);
            amask &= okb1;
            if (amask == 0) return bad_mask;
        }
        const __m256d inv_p1 = _mm256_div_pd(vone, _mm256_blendv_pd(vone, piv1, okm1));
        _mm256_store_pd(invd + ok1, inv_p1);
        const __m256d ak01 = _mm256_load_pd(rk0 + ok1);

        int i = k + 2;
        for (; i + 4 <= m; i += 4) {
            double * __restrict r0 = A + (size_t)(i + 0) * stride;
            double * __restrict r1 = A + (size_t)(i + 1) * stride;
            double * __restrict r2 = A + (size_t)(i + 2) * stride;
            double * __restrict r3 = A + (size_t)(i + 3) * stride;
            const __m256d l0a = _mm256_mul_pd(_mm256_load_pd(r0 + ok0), inv_p0);
            const __m256d l1a = _mm256_mul_pd(_mm256_load_pd(r1 + ok0), inv_p0);
            const __m256d l2a = _mm256_mul_pd(_mm256_load_pd(r2 + ok0), inv_p0);
            const __m256d l3a = _mm256_mul_pd(_mm256_load_pd(r3 + ok0), inv_p0);
            const __m256d l0b = _mm256_mul_pd(_mm256_fnmadd_pd(l0a, ak01, _mm256_load_pd(r0 + ok1)), inv_p1);
            const __m256d l1b = _mm256_mul_pd(_mm256_fnmadd_pd(l1a, ak01, _mm256_load_pd(r1 + ok1)), inv_p1);
            const __m256d l2b = _mm256_mul_pd(_mm256_fnmadd_pd(l2a, ak01, _mm256_load_pd(r2 + ok1)), inv_p1);
            const __m256d l3b = _mm256_mul_pd(_mm256_fnmadd_pd(l3a, ak01, _mm256_load_pd(r3 + ok1)), inv_p1);
            _mm256_store_pd(rhs + (size_t)(i + 0) * 4, _mm256_fnmadd_pd(l0b, rhsk1, _mm256_fnmadd_pd(l0a, rhsk0, _mm256_load_pd(rhs + (size_t)(i + 0) * 4))));
            _mm256_store_pd(rhs + (size_t)(i + 1) * 4, _mm256_fnmadd_pd(l1b, rhsk1, _mm256_fnmadd_pd(l1a, rhsk0, _mm256_load_pd(rhs + (size_t)(i + 1) * 4))));
            _mm256_store_pd(rhs + (size_t)(i + 2) * 4, _mm256_fnmadd_pd(l2b, rhsk1, _mm256_fnmadd_pd(l2a, rhsk0, _mm256_load_pd(rhs + (size_t)(i + 2) * 4))));
            _mm256_store_pd(rhs + (size_t)(i + 3) * 4, _mm256_fnmadd_pd(l3b, rhsk1, _mm256_fnmadd_pd(l3a, rhsk0, _mm256_load_pd(rhs + (size_t)(i + 3) * 4))));
            for (int j = k + 2; j < m; ++j) {
                const size_t oj = (size_t)j * 4;
                const __m256d a0j = _mm256_load_pd(rk0 + oj);
                const __m256d a1j = _mm256_load_pd(rk1 + oj);
                _mm256_store_pd(r0 + oj, _mm256_fnmadd_pd(l0b, a1j, _mm256_fnmadd_pd(l0a, a0j, _mm256_load_pd(r0 + oj))));
                _mm256_store_pd(r1 + oj, _mm256_fnmadd_pd(l1b, a1j, _mm256_fnmadd_pd(l1a, a0j, _mm256_load_pd(r1 + oj))));
                _mm256_store_pd(r2 + oj, _mm256_fnmadd_pd(l2b, a1j, _mm256_fnmadd_pd(l2a, a0j, _mm256_load_pd(r2 + oj))));
                _mm256_store_pd(r3 + oj, _mm256_fnmadd_pd(l3b, a1j, _mm256_fnmadd_pd(l3a, a0j, _mm256_load_pd(r3 + oj))));
            }
        }
        for (; i < m; ++i) {
            double * __restrict r0 = A + (size_t)i * stride;
            const __m256d l0a = _mm256_mul_pd(_mm256_load_pd(r0 + ok0), inv_p0);
            const __m256d l0b = _mm256_mul_pd(_mm256_fnmadd_pd(l0a, ak01, _mm256_load_pd(r0 + ok1)), inv_p1);
            _mm256_store_pd(rhs + (size_t)i * 4, _mm256_fnmadd_pd(l0b, rhsk1, _mm256_fnmadd_pd(l0a, rhsk0, _mm256_load_pd(rhs + (size_t)i * 4))));
            for (int j = k + 2; j < m; ++j) {
                const size_t oj = (size_t)j * 4;
                const __m256d a0j = _mm256_load_pd(rk0 + oj);
                const __m256d a1j = _mm256_load_pd(rk1 + oj);
                _mm256_store_pd(r0 + oj, _mm256_fnmadd_pd(l0b, a1j, _mm256_fnmadd_pd(l0a, a0j, _mm256_load_pd(r0 + oj))));
            }
        }
    }
    if (k < m) {
        double * __restrict rk = A + (size_t)k * stride;
        const __m256d piv = _mm256_load_pd(rk + (size_t)k * 4);
        const __m256d ok  = _mm256_cmp_pd(piv, vtny, _CMP_GT_OQ);
        const int ok_bits = _mm256_movemask_pd(ok);
        if (__builtin_expect((ok_bits & amask) != amask, 0)) {
            bad_mask |= (amask & ~ok_bits);
            amask &= ok_bits;
            if (amask == 0) return bad_mask;
        }
        _mm256_store_pd(invd + (size_t)k * 4, _mm256_div_pd(vone, _mm256_blendv_pd(vone, piv, ok)));
    }

    for (int i = m - 1; i >= 0; --i) {
        const double * __restrict ri = A + (size_t)i * stride;
        __m256d s = _mm256_load_pd(rhs + (size_t)i * 4);
        for (int j = i + 1; j < m; ++j) {
            s = _mm256_fnmadd_pd(_mm256_load_pd(ri + (size_t)j * 4), _mm256_load_pd(rhs + (size_t)j * 4), s);
        }
        _mm256_store_pd(rhs + (size_t)i * 4, _mm256_mul_pd(s, _mm256_load_pd(invd + (size_t)i * 4)));
    }
    return bad_mask;
}
#endif

int radmc_lvg_solve4_avx2(
    int mode, int nlev, int nlin, int npartner, int ntransmax, int ntempmax,
    int ld_pop, int active_mask, int has_len, int maxiter,
    double convcrit, double solving_speed, double kk_over_umass, double cc_over_sqrtpi,
    const double * __restrict gdeg,
    const double * __restrict edivk,
    const int * __restrict line_iup,
    const int * __restrict line_idown,
    const double * __restrict line_bdu,
    const double * __restrict line_bud,
    const double * __restrict line_aud,
    const double * __restrict line_gratio,
    const double * __restrict line_taucoef,
    const double * __restrict line_acoef_u,
    const double * __restrict line_inv_nu0,
    const double * __restrict bg_bpl,
    const int * __restrict col_ntemp,
    const int * __restrict col_ntrans,
    const double * __restrict col_temps,
    const int * __restrict col_iup,
    const int * __restrict col_idown,
    const double * __restrict col_rates_t,
    const double * __restrict gast4_in,
    const double * __restrict nrdens4_in,
    const double * __restrict velgrad4_in,
    const double * __restrict lscale4_in,
    const double * __restrict turb4_in,
    const double * __restrict cnd4_in,
    int * __restrict niter4_out,
    int * __restrict maser4_out,
    double * __restrict pop4_out)
{
#if RADMC_AVX2
    if (nlev < 2 || nlev > 64 || nlin < 0 || nlin > 256 || npartner < 1 || npartner > 8) {
        return active_mask & 15;
    }
    int amask = active_mask & 15;
    int fallback_mask = 0;
    if (amask == 0) return 0;

    /* Find a valid donor lane to fill inactive lanes safely */
    int donor = 0;
    while (donor < 4 && !(amask & (1 << donor))) ++donor;
    if (donor >= 4) return amask;

    double gast4[4] __attribute__((aligned(32)));
    double nrdens4[4] __attribute__((aligned(32)));
    double vg4[4] __attribute__((aligned(32)));
    double ls4[4] __attribute__((aligned(32)));
    double tb4[4] __attribute__((aligned(32)));
    for (int l = 0; l < 4; ++l) {
        const int src = (amask & (1 << l)) ? l : donor;
        gast4[l]   = gast4_in[src];
        nrdens4[l] = nrdens4_in[src];
        vg4[l]     = velgrad4_in[src];
        ls4[l]     = has_len ? lscale4_in[src] : 0.0;
        tb4[l]     = has_len ? turb4_in[src] : 0.0;
        niter4_out[l] = 0;
        maser4_out[l] = 0;
        if ((amask & (1 << l)) && !(gast4[l] > 0.0)) {
            fallback_mask |= (1 << l);
            amask &= ~(1 << l);
            gast4[l] = 10.0;
        }
    }
    if (amask == 0) return fallback_mask;
    /* Re-sanitize invalid lanes using a still-active donor */
    donor = 0;
    while (donor < 4 && !(amask & (1 << donor))) ++donor;
    for (int l = 0; l < 4; ++l) {
        if (!(amask & (1 << l))) {
            gast4[l] = gast4[donor]; nrdens4[l] = nrdens4[donor];
            vg4[l] = vg4[donor]; ls4[l] = ls4[donor]; tb4[l] = tb4[donor];
        }
    }

    const int m = nlev - 1;
    const size_t stride = (size_t)m * 4;
    const size_t mat_bytes = (size_t)m * (size_t)m * 4 * sizeof(double);
    const size_t rhs_bytes = (size_t)m * 4 * sizeof(double);

    double cmat4[63 * 63 * 4] __attribute__((aligned(32)));
    double Amat4[63 * 63 * 4] __attribute__((aligned(32)));
    double crhs4[63 * 4] __attribute__((aligned(32)));
    double cdiag4[63 * 4] __attribute__((aligned(32)));
    double rhs4[63 * 4] __attribute__((aligned(32)));
    double invd4[63 * 4] __attribute__((aligned(32)));
    double boltz4[64 * 4] __attribute__((aligned(32)));
    double invb4[64 * 4] __attribute__((aligned(32)));
    double pop4[64 * 4] __attribute__((aligned(32)));
    double pop_o1[64 * 4] __attribute__((aligned(32)));
    double pop_o2[64 * 4] __attribute__((aligned(32)));
    double pop_o3[64 * 4] __attribute__((aligned(32)));

    const __m256d vzero  = _mm256_setzero_pd();
    const __m256d vone   = _mm256_set1_pd(1.0);
    const __m256d v1e_290 = _mm256_set1_pd(1.0e-290);
    const __m256d vinvg  = _mm256_div_pd(vone, _mm256_load_pd(gast4));

    /* 1. Compute Boltzmann factors boltz4[i] = gdeg[i] * exp(-edivk[i] / gast) */
    int bok_bits = 15;
    for (int i = 0; i < nlev; ++i) {
        const __m256d x = _mm256_mul_pd(_mm256_set1_pd(edivk[i]), vinvg);
        const __m256d b = _mm256_mul_pd(_mm256_set1_pd(gdeg[i]), exp_neg_avx2_pd(x));
        _mm256_store_pd(boltz4 + (size_t)i * 4, b);
        const __m256d ok = _mm256_cmp_pd(b, v1e_290, _CMP_GT_OQ);
        bok_bits &= _mm256_movemask_pd(ok);
        const __m256d sb = _mm256_blendv_pd(vone, b, ok);
        _mm256_store_pd(invb4 + (size_t)i * 4, _mm256_div_pd(vone, sb));
    }
    if (__builtin_expect((bok_bits & amask) != amask, 0)) {
        fallback_mask |= (amask & ~bok_bits);
        amask &= bok_bits;
        if (amask == 0) return fallback_mask;
    }

    /* 2. Assemble negated collisional submatrix cmat4 = -M(2:n,2:n) and crhs4 = M(2:n,1) */
    memset(cmat4, 0, mat_bytes);
    memset(crhs4, 0, rhs_bytes);
    memset(cdiag4, 0, rhs_bytes);
    double cdiag0[4] = {0.0, 0.0, 0.0, 0.0};

    for (int p = 0; p < npartner; ++p) {
        const int nt  = col_ntemp[p];
        const int ntr = col_ntrans[p];
        if (nt < 1 || ntr <= 0) continue;
        const double * __restrict tarr = col_temps + (size_t)p * (size_t)ntempmax;
        const int * __restrict ciup    = col_iup   + (size_t)p * (size_t)ntransmax;
        const int * __restrict cidown  = col_idown + (size_t)p * (size_t)ntransmax;
        const double * __restrict rp   = col_rates_t + (size_t)p * (size_t)ntempmax * (size_t)ntransmax;

        int it[4];
        double w0_a[4] __attribute__((aligned(32)));
        double w1_a[4] __attribute__((aligned(32)));
        int any_nz = 0;
        for (int l = 0; l < 4; ++l) {
            const int src = (amask & (1 << l)) ? l : donor;
            const double T = gast4[src];
            const double cnd = cnd4_in[(size_t)p * 4 + (size_t)src];
            if (nt > 1 && T >= tarr[nt - 1]) {
                if (amask & (1 << l)) {
                    fallback_mask |= (1 << l);
                    amask &= ~(1 << l);
                }
                it[l] = 0; w0_a[l] = 0.0; w1_a[l] = 0.0;
                continue;
            }
            int idx;
            double eps;
            if (nt == 1 || T < tarr[0]) {
                idx = 0; eps = 0.0;
            } else {
                int lo = 0, hi = nt - 1;
                while (hi - lo > 1) {
                    const int mid = (lo + hi) >> 1;
                    if (T >= tarr[mid]) lo = mid; else hi = mid;
                }
                idx = lo;
                eps = (T - tarr[idx]) / (tarr[idx + 1] - tarr[idx]);
                if (eps < 0.0 || eps > 1.0) {
                    if (amask & (1 << l)) {
                        fallback_mask |= (1 << l);
                        amask &= ~(1 << l);
                    }
                    it[l] = 0; w0_a[l] = 0.0; w1_a[l] = 0.0;
                    continue;
                }
            }
            it[l] = idx;
            w0_a[l] = cnd * (1.0 - eps);
            w1_a[l] = cnd * eps;
            if (cnd != 0.0) any_nz = 1;
        }
        if (amask == 0) return fallback_mask;
        if (!any_nz) continue;

        const __m256d vw0 = _mm256_load_pd(w0_a);
        const __m256d vw1 = _mm256_load_pd(w1_a);
        const int same_it = (it[0] == it[1]) && (it[1] == it[2]) && (it[2] == it[3]);

        if (same_it) {
            const double * __restrict r0 = rp + (size_t)it[0] * (size_t)ntransmax;
            /* A single tabulated rate is constant. Do not fetch a second column. */
            const double * __restrict r1 = nt == 1 ? r0 : r0 + ntransmax;
            for (int tr = 0; tr < ntr; ++tr) {
                const int iu = ciup[tr] - 1;
                const int id = cidown[tr] - 1;
                const __m256d vrud = _mm256_fmadd_pd(vw0, _mm256_set1_pd(r0[tr]),
                                                     _mm256_mul_pd(vw1, _mm256_set1_pd(r1[tr])));
                const __m256d vrdu = _mm256_mul_pd(vrud,
                    _mm256_mul_pd(_mm256_load_pd(boltz4 + (size_t)iu * 4),
                                  _mm256_load_pd(invb4  + (size_t)id * 4)));
                if (id == 0) {
                    const size_t u = (size_t)(iu - 1);
                    _mm256_store_pd(crhs4 + u * 4, _mm256_add_pd(_mm256_load_pd(crhs4 + u * 4), vrdu));
                    _mm256_store_pd(cdiag4 + u * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + u * 4), vrud));
                    double tmp[4]; _mm256_storeu_pd(tmp, vrdu);
                    for (int l = 0; l < 4; ++l) cdiag0[l] += tmp[l];
                } else if (iu == 0) {
                    const size_t d = (size_t)(id - 1);
                    _mm256_store_pd(crhs4 + d * 4, _mm256_add_pd(_mm256_load_pd(crhs4 + d * 4), vrud));
                    _mm256_store_pd(cdiag4 + d * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + d * 4), vrdu));
                    double tmp[4]; _mm256_storeu_pd(tmp, vrud);
                    for (int l = 0; l < 4; ++l) cdiag0[l] += tmp[l];
                } else {
                    const size_t u = (size_t)(iu - 1), d = (size_t)(id - 1);
                    double * __restrict pud = cmat4 + u * stride + d * 4;
                    double * __restrict pdu = cmat4 + d * stride + u * 4;
                    _mm256_store_pd(pud, _mm256_sub_pd(_mm256_load_pd(pud), vrdu));
                    _mm256_store_pd(pdu, _mm256_sub_pd(_mm256_load_pd(pdu), vrud));
                    _mm256_store_pd(cdiag4 + u * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + u * 4), vrud));
                    _mm256_store_pd(cdiag4 + d * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + d * 4), vrdu));
                }
            }
        } else {
            const double * __restrict r0_0 = rp + (size_t)it[0] * (size_t)ntransmax;
            const double * __restrict r1_0 = rp + (size_t)(it[0] + 1) * (size_t)ntransmax;
            const double * __restrict r0_1 = rp + (size_t)it[1] * (size_t)ntransmax;
            const double * __restrict r1_1 = rp + (size_t)(it[1] + 1) * (size_t)ntransmax;
            const double * __restrict r0_2 = rp + (size_t)it[2] * (size_t)ntransmax;
            const double * __restrict r1_2 = rp + (size_t)(it[2] + 1) * (size_t)ntransmax;
            const double * __restrict r0_3 = rp + (size_t)it[3] * (size_t)ntransmax;
            const double * __restrict r1_3 = rp + (size_t)(it[3] + 1) * (size_t)ntransmax;
            for (int tr = 0; tr < ntr; ++tr) {
                const int iu = ciup[tr] - 1;
                const int id = cidown[tr] - 1;
                const __m256d vr0 = _mm256_set_pd(r0_3[tr], r0_2[tr], r0_1[tr], r0_0[tr]);
                const __m256d vr1 = _mm256_set_pd(r1_3[tr], r1_2[tr], r1_1[tr], r1_0[tr]);
                const __m256d vrud = _mm256_fmadd_pd(vw0, vr0, _mm256_mul_pd(vw1, vr1));
                const __m256d vrdu = _mm256_mul_pd(vrud,
                    _mm256_mul_pd(_mm256_load_pd(boltz4 + (size_t)iu * 4),
                                  _mm256_load_pd(invb4  + (size_t)id * 4)));
                if (id == 0) {
                    const size_t u = (size_t)(iu - 1);
                    _mm256_store_pd(crhs4 + u * 4, _mm256_add_pd(_mm256_load_pd(crhs4 + u * 4), vrdu));
                    _mm256_store_pd(cdiag4 + u * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + u * 4), vrud));
                    double tmp[4]; _mm256_storeu_pd(tmp, vrdu);
                    for (int l = 0; l < 4; ++l) cdiag0[l] += tmp[l];
                } else if (iu == 0) {
                    const size_t d = (size_t)(id - 1);
                    _mm256_store_pd(crhs4 + d * 4, _mm256_add_pd(_mm256_load_pd(crhs4 + d * 4), vrud));
                    _mm256_store_pd(cdiag4 + d * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + d * 4), vrdu));
                    double tmp[4]; _mm256_storeu_pd(tmp, vrud);
                    for (int l = 0; l < 4; ++l) cdiag0[l] += tmp[l];
                } else {
                    const size_t u = (size_t)(iu - 1), d = (size_t)(id - 1);
                    double * __restrict pud = cmat4 + u * stride + d * 4;
                    double * __restrict pdu = cmat4 + d * stride + u * 4;
                    _mm256_store_pd(pud, _mm256_sub_pd(_mm256_load_pd(pud), vrdu));
                    _mm256_store_pd(pdu, _mm256_sub_pd(_mm256_load_pd(pdu), vrud));
                    _mm256_store_pd(cdiag4 + u * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + u * 4), vrud));
                    _mm256_store_pd(cdiag4 + d * 4, _mm256_add_pd(_mm256_load_pd(cdiag4 + d * 4), vrdu));
                }
            }
        }
    }

    int diag_ok_bits = 15;
    for (int l = 0; l < 4; ++l) {
        if (!(cdiag0[l] > 0.0)) diag_ok_bits &= ~(1 << l);
    }
    for (int i = 0; i < m; ++i) {
        const __m256d cd = _mm256_load_pd(cdiag4 + (size_t)i * 4);
        _mm256_store_pd(cmat4 + (size_t)i * stride + (size_t)i * 4, cd);
        diag_ok_bits &= _mm256_movemask_pd(_mm256_cmp_pd(cd, vzero, _CMP_GT_OQ));
    }

    /* Mode 4: Optically thin non-LTE (beta = 1, Jbar = 0, single solve) */
    if (mode == 4) {
        for (int il = 0; il < nlin; ++il) {
            const int iu = line_iup[il] - 1;
            const int id = line_idown[il] - 1;
            const __m256d vrud = _mm256_set1_pd(line_aud[il]);
            if (id == 0) {
                const size_t u = (size_t)(iu - 1);
                double * __restrict puu = cmat4 + u * stride + u * 4;
                _mm256_store_pd(puu, _mm256_add_pd(_mm256_load_pd(puu), vrud));
            } else if (iu == 0) {
                const size_t d = (size_t)(id - 1);
                _mm256_store_pd(crhs4 + d * 4, _mm256_add_pd(_mm256_load_pd(crhs4 + d * 4), vrud));
            } else {
                const size_t u = (size_t)(iu - 1), d = (size_t)(id - 1);
                double * __restrict puu = cmat4 + u * stride + u * 4;
                double * __restrict pdu = cmat4 + d * stride + u * 4;
                _mm256_store_pd(puu, _mm256_add_pd(_mm256_load_pd(puu), vrud));
                _mm256_store_pd(pdu, _mm256_sub_pd(_mm256_load_pd(pdu), vrud));
            }
        }
        const int bad = mmat_solve4_avx2(m, cmat4, crhs4, invd4, amask);
        if (bad) { fallback_mask |= bad; amask &= ~bad; if (amask == 0) return fallback_mask; }
        __m256d sumz = vone;
        int neg_bits = 0;
        for (int j = 0; j < m; ++j) {
            const __m256d zj = _mm256_load_pd(crhs4 + (size_t)j * 4);
            neg_bits |= _mm256_movemask_pd(_mm256_cmp_pd(zj, vzero, _CMP_LT_OQ));
            sumz = _mm256_add_pd(sumz, zj);
        }
        double sumz_a[4];
        _mm256_storeu_pd(sumz_a, sumz);
        for (int l = 0; l < 4; ++l) {
            if ((amask & (1 << l)) && ((neg_bits & (1 << l)) || !(sumz_a[l] >= 1.0 && isfinite(sumz_a[l])))) {
                fallback_mask |= (1 << l);
                amask &= ~(1 << l);
            }
        }
        if (amask == 0) return fallback_mask;
        const __m256d x0 = _mm256_div_pd(vone, sumz);
        const __m256d nrd = _mm256_load_pd(nrdens4);
        double p0[4];
        _mm256_storeu_pd(p0, _mm256_mul_pd(x0, nrd));
        for (int l = 0; l < 4; ++l) {
            if (amask & (1 << l)) pop4_out[(size_t)l * (size_t)ld_pop + 0] = p0[l];
        }
        const __m256d x0_nrd = _mm256_mul_pd(x0, nrd);
        for (int j = 0; j < m; ++j) {
            double pj[4];
            _mm256_storeu_pd(pj, _mm256_mul_pd(_mm256_load_pd(crhs4 + (size_t)j * 4), x0_nrd));
            for (int l = 0; l < 4; ++l) {
                if (amask & (1 << l)) pop4_out[(size_t)l * (size_t)ld_pop + (size_t)(j + 1)] = pj[l];
            }
        }
        return fallback_mask;
    }

    /* Mode 3: LVG iteration */
    if (__builtin_expect((diag_ok_bits & amask) != amask, 0)) {
        fallback_mask |= (amask & ~diag_ok_bits);
        amask &= diag_ok_bits;
        if (amask == 0) return fallback_mask;
    }

    double nrd_vg4[4] __attribute__((aligned(32)));
    double nrd_ls4[4] __attribute__((aligned(32)));
    double has_vg_mask_a[4] __attribute__((aligned(32)));
    for (int l = 0; l < 4; ++l) {
        if (vg4[l] > 0.0) {
            nrd_vg4[l] = nrdens4[l] / (vg4[l] + 1.0e-90);
            has_vg_mask_a[l] = 1.0;
        } else {
            nrd_vg4[l] = 0.0;
            has_vg_mask_a[l] = 0.0;
        }
        if (has_len) {
            const double a_lw = sqrt(tb4[l] * tb4[l] + 2.0 * kk_over_umass * gast4[l]);
            nrd_ls4[l] = nrdens4[l] * ls4[l] * (cc_over_sqrtpi / a_lw);
        } else {
            nrd_ls4[l] = 0.0;
        }
    }
    const __m256d vnrd_vg  = _mm256_load_pd(nrd_vg4);
    const __m256d vnrd_ls  = _mm256_load_pd(nrd_ls4);
    const __m256d m_has_vg = _mm256_cmp_pd(_mm256_load_pd(has_vg_mask_a), vzero, _CMP_GT_OQ);

    const __m256d v1e90   = _mm256_set1_pd(1.0e90);
    const __m256d v1e_30  = _mm256_set1_pd(1.0e-30);
    const __m256d v1e_90  = _mm256_set1_pd(1.0e-90);
    const __m256d v1e_5   = _mm256_set1_pd(1.0e-5);
    const __m256d v700    = _mm256_set1_pd(700.0);
    const __m256d vhalf   = _mm256_set1_pd(0.5);
    const __m256d v1_6    = _mm256_set1_pd(1.0 / 6.0);
    const __m256d vspd    = _mm256_set1_pd(solving_speed);
    const __m256d v1mspd  = _mm256_set1_pd(1.0 - solving_speed);
    const __m256d vccrit  = _mm256_set1_pd(convcrit);
    const __m256d vsign   = _mm256_set1_pd(-0.0);

    const size_t pop_bytes = (size_t)nlev * 4 * sizeof(double);
    memset(pop4, 0, pop_bytes);
    memset(pop_o1, 0, pop_bytes);
    memset(pop_o2, 0, pop_bytes);
    memset(pop_o3, 0, pop_bytes);

    int ng_just_bits = 0;

    for (int iter = 1; iter <= maxiter; ++iter) {
        int maser_bits = 0;
        memcpy(pop_o3, pop_o2, pop_bytes);
        memcpy(pop_o2, pop_o1, pop_bytes);
        memcpy(pop_o1, pop4,   pop_bytes);

        if (iter == 1) {
            __m256d sb = vzero;
            for (int i = 0; i < nlev; ++i) sb = _mm256_add_pd(sb, _mm256_load_pd(boltz4 + (size_t)i * 4));
            const __m256d inv_sb = _mm256_div_pd(vone, sb);
            for (int i = 0; i < nlev; ++i) {
                _mm256_store_pd(pop4 + (size_t)i * 4, _mm256_mul_pd(_mm256_load_pd(boltz4 + (size_t)i * 4), inv_sb));
            }
        } else {
            memcpy(Amat4, cmat4, mat_bytes);
            memcpy(rhs4,  crhs4, rhs_bytes);

            for (int il = 0; il < nlin; ++il) {
                const int iu = line_iup[il] - 1;
                const int id = line_idown[il] - 1;
                const __m256d vdum = _mm256_fmsub_pd(_mm256_load_pd(pop4 + (size_t)id * 4),
                                                     _mm256_set1_pd(line_gratio[il]),
                                                     _mm256_load_pd(pop4 + (size_t)iu * 4));
                __m256d vtau = _mm256_blendv_pd(v1e90,
                    _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(line_taucoef[il]), vnrd_vg), vdum),
                    m_has_vg);
                if (has_len) {
                    const __m256d t0c = _mm256_set1_pd(line_acoef_u[il] * line_inv_nu0[il]);
                    const __m256d t0  = _mm256_mul_pd(_mm256_mul_pd(t0c, vnrd_ls), vdum);
                    vtau = _mm256_min_pd(vtau, t0);
                }
                const int m_neg = _mm256_movemask_pd(_mm256_cmp_pd(vtau, vzero, _CMP_LT_OQ));
                if (__builtin_expect(m_neg != 0, 0)) {
                    maser_bits |= m_neg;
                    vtau = _mm256_max_pd(vtau, vzero);
                }

                /* Escape probability beta = (1 - exp(-tau)) / tau */
                __m256d vbeta;
                const int m_gt1e5 = _mm256_movemask_pd(_mm256_cmp_pd(vtau, v1e_5, _CMP_GT_OQ));
                if (m_gt1e5 == 0) {
                    vbeta = _mm256_fmadd_pd(_mm256_mul_pd(vtau, vtau), v1_6,
                                            _mm256_fnmadd_pd(vhalf, vtau, vone));
                } else {
                    const __m256d tsafe = _mm256_max_pd(vtau, v1e_30);
                    const __m256d t_exp = exp_neg_avx2_pd(vtau);
                    const __m256d m700  = _mm256_cmp_pd(vtau, v700, _CMP_GT_OQ);
                    const __m256d num   = _mm256_blendv_pd(_mm256_sub_pd(vone, t_exp), vone, m700);
                    const __m256d b_hi  = _mm256_min_pd(_mm256_div_pd(num, tsafe), vone);
                    if (m_gt1e5 == 15) {
                        vbeta = b_hi;
                    } else {
                        const __m256d b_lo = _mm256_fmadd_pd(_mm256_mul_pd(vtau, vtau), v1_6,
                                                             _mm256_fnmadd_pd(vhalf, vtau, vone));
                        vbeta = _mm256_blendv_pd(b_lo, b_hi, _mm256_cmp_pd(vtau, v1e_5, _CMP_GT_OQ));
                    }
                }

                const __m256d vJbar = _mm256_mul_pd(vbeta, _mm256_set1_pd(bg_bpl[il]));
                const __m256d vrdu  = _mm256_mul_pd(_mm256_set1_pd(line_bdu[il]), vJbar);
                const __m256d vrud  = _mm256_fmadd_pd(_mm256_set1_pd(line_bud[il]), vJbar,
                                                      _mm256_mul_pd(_mm256_set1_pd(line_aud[il]), vbeta));

                if (id == 0) {
                    const size_t u = (size_t)(iu - 1);
                    double * __restrict puu = Amat4 + u * stride + u * 4;
                    _mm256_store_pd(rhs4 + u * 4, _mm256_add_pd(_mm256_load_pd(rhs4 + u * 4), vrdu));
                    _mm256_store_pd(puu, _mm256_add_pd(_mm256_load_pd(puu), vrud));
                } else if (iu == 0) {
                    const size_t d = (size_t)(id - 1);
                    double * __restrict pdd = Amat4 + d * stride + d * 4;
                    _mm256_store_pd(rhs4 + d * 4, _mm256_add_pd(_mm256_load_pd(rhs4 + d * 4), vrud));
                    _mm256_store_pd(pdd, _mm256_add_pd(_mm256_load_pd(pdd), vrdu));
                } else {
                    const size_t u = (size_t)(iu - 1), d = (size_t)(id - 1);
                    double * __restrict pud = Amat4 + u * stride + d * 4;
                    double * __restrict puu = Amat4 + u * stride + u * 4;
                    double * __restrict pdu = Amat4 + d * stride + u * 4;
                    double * __restrict pdd = Amat4 + d * stride + d * 4;
                    _mm256_store_pd(pud, _mm256_sub_pd(_mm256_load_pd(pud), vrdu));
                    _mm256_store_pd(puu, _mm256_add_pd(_mm256_load_pd(puu), vrud));
                    _mm256_store_pd(pdu, _mm256_sub_pd(_mm256_load_pd(pdu), vrud));
                    _mm256_store_pd(pdd, _mm256_add_pd(_mm256_load_pd(pdd), vrdu));
                }
            }

            const int bad = mmat_solve4_avx2(m, Amat4, rhs4, invd4, amask);
            if (__builtin_expect(bad != 0, 0)) {
                fallback_mask |= bad;
                amask &= ~bad;
                if (amask == 0) break;
            }

            __m256d sumz = vone;
            int neg_bits = 0;
            for (int j = 0; j < m; ++j) {
                const __m256d zj = _mm256_load_pd(rhs4 + (size_t)j * 4);
                neg_bits |= _mm256_movemask_pd(_mm256_cmp_pd(zj, vzero, _CMP_LT_OQ));
                sumz = _mm256_add_pd(sumz, zj);
            }
            double sumz_a[4];
            _mm256_storeu_pd(sumz_a, sumz);
            for (int l = 0; l < 4; ++l) {
                if ((amask & (1 << l)) && ((neg_bits & (1 << l)) || !(sumz_a[l] >= 1.0 && isfinite(sumz_a[l])))) {
                    fallback_mask |= (1 << l);
                    amask &= ~(1 << l);
                    sumz_a[l] = 1.0;
                }
            }
            if (amask == 0) break;
            const __m256d x0 = _mm256_div_pd(vone, _mm256_loadu_pd(sumz_a));
            _mm256_store_pd(pop4, x0);
            for (int j = 0; j < m; ++j) {
                _mm256_store_pd(pop4 + (size_t)(j + 1) * 4,
                                _mm256_mul_pd(_mm256_load_pd(rhs4 + (size_t)j * 4), x0));
            }
        }

        /* Clamp line levels < 1e-30 */
        for (int il = 0; il < nlin; ++il) {
            const size_t iu = (size_t)(line_iup[il] - 1) * 4;
            const size_t id = (size_t)(line_idown[il] - 1) * 4;
            _mm256_store_pd(pop4 + iu, _mm256_max_pd(_mm256_load_pd(pop4 + iu), v1e_30));
            _mm256_store_pd(pop4 + id, _mm256_max_pd(_mm256_load_pd(pop4 + id), v1e_30));
        }

        /* Flip-flop detection & damping */
        int doslow_bits = 0;
        const int chk_ff = amask & ~ng_just_bits;
        if (chk_ff != 0) {
            for (int i = 0; i < nlev; ++i) {
                const size_t oi = (size_t)i * 4;
                const __m256d d0 = _mm256_sub_pd(_mm256_load_pd(pop4 + oi),   _mm256_load_pd(pop_o1 + oi));
                const __m256d d1 = _mm256_sub_pd(_mm256_load_pd(pop_o1 + oi), _mm256_load_pd(pop_o2 + oi));
                doslow_bits |= _mm256_movemask_pd(_mm256_cmp_pd(_mm256_mul_pd(d0, d1), vzero, _CMP_LT_OQ));
            }
            doslow_bits &= chk_ff;
        }
        ng_just_bits = 0;
        if (doslow_bits != 0) {
            const __m256d m_slow = mask4_from_bits(doslow_bits);
            for (int i = 0; i < nlev; ++i) {
                const size_t oi = (size_t)i * 4;
                const __m256d p  = _mm256_load_pd(pop4 + oi);
                const __m256d p1 = _mm256_load_pd(pop_o1 + oi);
                const __m256d pd = _mm256_fmadd_pd(vspd, p, _mm256_mul_pd(v1mspd, p1));
                _mm256_store_pd(pop4 + oi, _mm256_blendv_pd(p, pd, m_slow));
            }
        }

        /* Convergence check (iter > 1) */
        int conv_bits = 0;
        if (iter > 1) {
            int not_conv_bits = 0;
            for (int i = 0; i < nlev; ++i) {
                const size_t oi = (size_t)i * 4;
                const __m256d p   = _mm256_load_pd(pop4 + oi);
                const __m256d p1  = _mm256_load_pd(pop_o1 + oi);
                const __m256d diff = _mm256_andnot_pd(vsign, _mm256_sub_pd(p, p1));
                const __m256d lim  = _mm256_mul_pd(vccrit, _mm256_add_pd(p1, v1e_90));
                not_conv_bits |= _mm256_movemask_pd(_mm256_cmp_pd(diff, lim, _CMP_GT_OQ));
                if ((not_conv_bits & amask) == amask) break;
            }
            conv_bits = amask & ~not_conv_bits;
            if (conv_bits != 0) {
                for (int l = 0; l < 4; ++l) {
                    if (conv_bits & (1 << l)) {
                        const double nrd = nrdens4[l];
                        double * __restrict dst = pop4_out + (size_t)l * (size_t)ld_pop;
                        for (int i = 0; i < nlev; ++i) dst[i] = nrd * pop4[(size_t)i * 4 + (size_t)l];
                        niter4_out[l] = iter;
                        maser4_out[l] = (maser_bits & (1 << l)) ? 1 : 0;
                        amask &= ~(1 << l);
                    }
                }
                if (amask == 0) break;
            }
        }

        /* 3-point Ng acceleration for slowly-converging lanes (iter >= 12, every 4 iters) */
        if (iter >= 12 && ((iter - 8) & 3) == 0) {
            const int ng_cand = amask & ~doslow_bits & ~maser_bits;
            if (ng_cand != 0) {
                for (int l = 0; l < 4; ++l) {
                    if (!(ng_cand & (1 << l))) continue;
                    double a11 = 0.0, a12 = 0.0, a22 = 0.0, b1 = 0.0, b2 = 0.0;
                    for (int i = 0; i < nlev; ++i) {
                        const size_t idx = (size_t)i * 4 + (size_t)l;
                        const double p0 = pop4[idx], p1 = pop_o1[idx], p2 = pop_o2[idx], p3 = pop_o3[idx];
                        const double d0 = p0 - p1, d1 = p1 - p2, d2 = p2 - p3;
                        const double D1 = d0 - d1, D2 = d0 - d2;
                        double w = 1.0 / (p0 + 1.0e-30);
                        w *= w;
                        a11 += w * D1 * D1;
                        a12 += w * D1 * D2;
                        a22 += w * D2 * D2;
                        b1  += w * D1 * d0;
                        b2  += w * D2 * d0;
                    }
                    const double det = a11 * a22 - a12 * a12;
                    if (a11 > 0.0 && a22 > 0.0 && det > 1.0e-28 * a11 * a22) {
                        const double na = (a22 * b1 - a12 * b2) / det;
                        const double nb = (a11 * b2 - a12 * b1) / det;
                        if (fabs(na) + fabs(nb) < 20.0) {
                            const double nc = 1.0 - na - nb;
                            double xng[64], nsum = 0.0;
                            int nok = 1;
                            for (int i = 0; i < nlev; ++i) {
                                const size_t idx = (size_t)i * 4 + (size_t)l;
                                const double xv = nc * pop4[idx] + na * pop_o1[idx] + nb * pop_o2[idx];
                                if (xv <= 1.0e-30) { nok = 0; break; }
                                xng[i] = xv;
                                nsum += xv;
                            }
                            if (nok && fabs(nsum - 1.0) < 1.0e-2) {
                                const double invs = 1.0 / nsum;
                                for (int i = 0; i < nlev; ++i) pop4[(size_t)i * 4 + (size_t)l] = xng[i] * invs;
                                ng_just_bits |= (1 << l);
                            }
                        }
                    }
                }
            }
        }
    }

    fallback_mask |= amask;
    return fallback_mask;
#else
    (void)mode; (void)nlev; (void)nlin; (void)npartner; (void)ntransmax; (void)ntempmax;
    (void)ld_pop; (void)has_len; (void)maxiter; (void)convcrit; (void)solving_speed;
    (void)kk_over_umass; (void)cc_over_sqrtpi; (void)gdeg; (void)edivk;
    (void)line_iup; (void)line_idown; (void)line_bdu; (void)line_bud; (void)line_aud;
    (void)line_gratio; (void)line_taucoef; (void)line_acoef_u; (void)line_inv_nu0;
    (void)bg_bpl; (void)col_ntemp; (void)col_ntrans; (void)col_temps;
    (void)col_iup; (void)col_idown; (void)col_rates_t;
    (void)gast4_in; (void)nrdens4_in; (void)velgrad4_in; (void)lscale4_in; (void)turb4_in;
    (void)cnd4_in; (void)niter4_out; (void)maser4_out; (void)pop4_out;
    return active_mask & 15;
#endif
}
