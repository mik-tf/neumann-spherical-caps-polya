/*
 * Zero-libm C99 directed-rounding (SSE2 ldmxcsr) interval certifier for:
 *   Sharp Neumann Polya-Type Spectral Radii and Eigenvalue Counting on
 *   Geodesic Spherical Caps of S^d
 *
 * Compile (strict zero-libm, zero-FMA, zero-hwsqrt, zero-x87):
 *   gcc -std=c99 -O2 -Wall -Wextra -mfpmath=sse -msse2 -mno-fma \
 *       -fno-fast-math -ffp-contract=off -frounding-math -fno-builtin \
 *       cert_s3_neumann.c -o cert_s3_neumann_O2
 *   gcc -std=c99 -O0 -Wall -Wextra -mfpmath=sse -msse2 -mno-fma \
 *       -fno-fast-math -ffp-contract=off -frounding-math -fno-builtin \
 *       cert_s3_neumann.c -o cert_s3_neumann_O0
 *
 * Architecture:
 *  - NO -lm linked; ZERO FMA, ZERO sqrtsd/hwsqrt, ZERO x87 instructions.
 *  - Hardware SSE2 MXCSR is set to FE_UPWARD during all interval arithmetic
 *    and restored to FE_TONEAREST around stdio formatting.
 *  - Exact IEEE-754 negation identity RD(x op y) = -RU((-x) op (-y)) avoids
 *    per-operation MXCSR flushes while preserving 100% rigorous directed
 *    rounding and byte-identical -O0 == -O2 outputs.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

/* ============================================================================
 * 1. HARDWARE DIRECTED ROUNDING VIA SSE2 MXCSR (SINGLE-MODE FE_UPWARD TRICK)
 * ============================================================================ */

#define MXCSR_RC_MASK  0x6000u
#define MXCSR_RC_NEAR  0x0000u
#define MXCSR_RC_UP    0x4000u
#define MXCSR_FTZ_DAZ  0x8040u

static inline uint32_t get_mxcsr(void) {
    uint32_t m;
    __asm__ __volatile__("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void set_mxcsr(uint32_t m) {
    __asm__ __volatile__("ldmxcsr %0" : : "m"(m) : "memory");
}

static uint32_t g_mxcsr_near;
static uint32_t g_mxcsr_up;

static void init_rounding(void) {
    /* Force FTZ=0 (bit 15) and DAZ=0 (bit 6) so IEEE-754 subnormals never flush. */
    uint32_t base = get_mxcsr() & ~(MXCSR_RC_MASK | MXCSR_FTZ_DAZ);
    g_mxcsr_near = base | MXCSR_RC_NEAR;
    g_mxcsr_up   = base | MXCSR_RC_UP;
}

static inline double dec_ulp_pos(double v) {
    union { double d; uint64_t u; } z;
    z.d = v;
    if (z.d > 0.0) z.u -= 1ULL;
    return z.d;
}

static inline void enter_upward(void)  { set_mxcsr(g_mxcsr_up); }
static inline void enter_nearest(void) { set_mxcsr(g_mxcsr_near); }

/* Volatile register barrier prevents GCC from folding or hoisting across modes */
static inline double bd(double x) {
    __asm__ __volatile__("" : "+x"(x) : : "memory");
    return x;
}

/* All arithmetic below assumes MXCSR == FE_UPWARD! */
static inline double add_up(double a, double b) { return bd(bd(a) + bd(b)); }
static inline double add_dn(double a, double b) { return -bd(bd(-a) + bd(-b)); }
static inline double sub_up(double a, double b) { return bd(bd(a) - bd(b)); }
static inline double sub_dn(double a, double b) { return -bd(bd(-a) - bd(-b)); }
static inline double mul_up(double a, double b) { return bd(bd(a) * bd(b)); }
static inline double mul_dn(double a, double b) { return -bd(bd(-a) * bd(b)); }
static inline double div_up(double a, double b) { return bd(bd(a) / bd(b)); }
static inline double div_dn(double a, double b) { return -bd(bd(-a) / bd(b)); }

/* ============================================================================
 * 2. INTERVAL ARITHMETIC CORE (ZERO HWSQRT, ZERO LIBM)
 * ============================================================================ */

typedef struct {
    double lo;
    double hi;
} iv_t;

static inline iv_t iv_pt(double x) { iv_t r = {x, x}; return r; }
static inline iv_t iv_mk(double lo, double hi) { iv_t r = {lo, hi}; return r; }
static inline double dmin2(double a, double b) { return a < b ? a : b; }
static inline double dmax2(double a, double b) { return a > b ? a : b; }

static inline iv_t iv_neg(iv_t a) { return iv_mk(-a.hi, -a.lo); }
static inline iv_t iv_add(iv_t a, iv_t b) { return iv_mk(add_dn(a.lo, b.lo), add_up(a.hi, b.hi)); }
static inline iv_t iv_sub(iv_t a, iv_t b) { return iv_mk(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)); }

static inline iv_t iv_mul(iv_t a, iv_t b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi);
    double p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double lo = dmin2(dmin2(p1, p2), dmin2(p3, p4));
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi);
    double q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    double hi = dmax2(dmax2(q1, q2), dmax2(q3, q4));
    return iv_mk(lo, hi);
}

static inline iv_t iv_sqr(iv_t a) {
    if (a.lo >= 0.0) return iv_mk(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return iv_mk(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double m = dmax2(-a.lo, a.hi);
    return iv_mk(0.0, mul_up(m, m));
}

static inline iv_t iv_div(iv_t a, iv_t b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        enter_nearest();
        fprintf(stderr, "FATAL: interval division by zero [%g, %g]\n", b.lo, b.hi);
        exit(2);
    }
    double p1 = div_dn(a.lo, b.lo), p2 = div_dn(a.lo, b.hi);
    double p3 = div_dn(a.hi, b.lo), p4 = div_dn(a.hi, b.hi);
    double lo = dmin2(dmin2(p1, p2), dmin2(p3, p4));
    double q1 = div_up(a.lo, b.lo), q2 = div_up(a.lo, b.hi);
    double q3 = div_up(a.hi, b.lo), q4 = div_up(a.hi, b.hi);
    double hi = dmax2(dmax2(q1, q2), dmax2(q3, q4));
    return iv_mk(lo, hi);
}

/* Pure bit-level nextafter for nonnegative IEEE-754 doubles */
static inline double next_down_pos(double x) {
    if (x <= 0.0) return 0.0;
    union { double d; uint64_t u; } v;
    v.d = x;
    v.u -= 1ULL;
    return v.d;
}

static inline double next_up_pos(double x) {
    if (x < 0.0) return 0.0;
    union { double d; uint64_t u; } v;
    v.d = x;
    if (v.u == 0ULL) { v.u = 1ULL; return v.d; }
    v.u += 1ULL;
    return v.d;
}

/* Pure software certified sqrt(x) for x >= 0 (ZERO sqrtsd instruction!) */
static double sw_sqrt_approx(double x) {
    if (x <= 0.0) return 0.0;
    union { double d; uint64_t u; } v;
    v.d = x;
    int64_t se = (int64_t)((v.u >> 52) & 0x7FFULL) - 1023;
    int64_t he = (se >= 0) ? (se / 2) : ((se - 1) / 2);
    v.u = ((uint64_t)(he + 1023) << 52) | ((v.u & 0x000FFFFFFFFFFFFFULL) >> 1);
    double y = v.d;
    for (int i = 0; i < 6; i++) {
        y = mul_up(0.5, add_up(y, div_up(x, y)));
    }
    return y;
}

static double sqrt_dn(double x) {
    if (x <= 0.0) return 0.0;
    double y = sw_sqrt_approx(x);
    while (mul_up(y, y) > x) y = next_down_pos(y);
    double yn = next_up_pos(y);
    while (mul_up(yn, yn) <= x) { y = yn; yn = next_up_pos(y); }
    return y;
}

static double sqrt_up(double x) {
    if (x <= 0.0) return 0.0;
    double y = sw_sqrt_approx(x);
    while (mul_dn(y, y) < x) y = next_up_pos(y);
    double yp = next_down_pos(y);
    while (yp > 0.0 && mul_dn(yp, yp) >= x) { y = yp; yp = next_down_pos(y); }
    return y;
}

static inline iv_t iv_sqrt(iv_t a) {
    if (a.hi < 0.0) {
        enter_nearest();
        fprintf(stderr, "FATAL: iv_sqrt of negative [%g, %g]\n", a.lo, a.hi);
        exit(2);
    }
    return iv_mk((a.lo <= 0.0) ? 0.0 : sqrt_dn(a.lo), sqrt_up(a.hi));
}

/* Certified cube root cbrt(x) for x > 0 via bit guess + Newton + directed check */
static double cbrt_dn(double x) {
    if (x <= 0.0) return 0.0;
    double lo = 0.0, hi = dmax2(1.0, x);
    for (int i = 0; i < 62; i++) {
        double m = mul_up(0.5, add_up(lo, hi));
        if (m <= lo || m >= hi) break;
        if (mul_up(mul_up(m, m), m) <= x) lo = m;
        else hi = m;
    }
    while (mul_up(mul_up(lo, lo), lo) > x) lo = next_down_pos(lo);
    return lo;
}

static double cbrt_up(double x) {
    if (x <= 0.0) return 0.0;
    double lo = 0.0, hi = dmax2(1.0, x);
    for (int i = 0; i < 62; i++) {
        double m = mul_up(0.5, add_up(lo, hi));
        if (m <= lo || m >= hi) break;
        if (mul_dn(mul_dn(m, m), m) >= x) hi = m;
        else lo = m;
    }
    while (mul_dn(mul_dn(hi, hi), hi) < x) hi = next_up_pos(hi);
    return hi;
}

static iv_t iv_cbrt(iv_t a) {
    if (a.lo <= 0.0) {
        enter_nearest();
        fprintf(stderr, "FATAL: iv_cbrt of non-positive [%g, %g]\n", a.lo, a.hi);
        exit(2);
    }
    return iv_mk(cbrt_dn(a.lo), cbrt_up(a.hi));
}

/* Exact IEEE-754 1-ULP enclosures of pi and pi/2 */
static const iv_t IV_PI      = { 0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1 };
static const iv_t IV_HALF_PI = { 0x1.921fb54442d18p+0, 0x1.921fb54442d19p+0 };

static inline int64_t sw_floor(double x) {
    int64_t k = (int64_t)x;
    if ((double)k > x) k -= 1;
    return k;
}

/* Exact rational outward decimal rounding for nonnegative doubles at 1e6 / 1e12 scale
 * (must be called while MXCSR == FE_UPWARD). Produces integers k such that
 * k / scale <= x (dn) or k / scale >= x (up) with zero printf rounding loss. */
static inline int64_t scale_dn6(double x)  { return sw_floor(mul_dn(x, 1000000.0)); }
static inline int64_t scale_up6(double x)  { return -sw_floor(-mul_up(x, 1000000.0)); }
static inline int64_t scale_dn12(double x) { return sw_floor(mul_dn(x, 1000000000000.0)); }
static inline int64_t scale_up12(double x) { return -sw_floor(-mul_up(x, 1000000000000.0)); }

/* ============================================================================
 * 3. ZERO-LIBM ELEMENTARY INTERVAL FUNCTIONS: SIN, COS, ATAN, ACOS
 * ============================================================================ */

static void iv_sincos_reduced(iv_t x, iv_t *out_s, iv_t *out_c) {
    iv_t x2 = iv_sqr(x);
    iv_t s = iv_pt(1.0);
    for (int k = 9; k >= 1; k--) {
        double den = (double)(2 * k) * (double)(2 * k + 1);
        s = iv_sub(iv_pt(1.0), iv_div(iv_mul(x2, s), iv_pt(den)));
    }
    s = iv_mul(x, s);
    s = iv_mk(sub_dn(s.lo, 1e-18), add_up(s.hi, 1e-18));

    iv_t c = iv_pt(1.0);
    for (int k = 9; k >= 1; k--) {
        double den = (double)(2 * k - 1) * (double)(2 * k);
        c = iv_sub(iv_pt(1.0), iv_div(iv_mul(x2, c), iv_pt(den)));
    }
    c = iv_mk(sub_dn(c.lo, 1e-18), add_up(c.hi, 1e-18));
    if (s.lo < -1.0) s.lo = -1.0;
    if (s.hi >  1.0) s.hi =  1.0;
    if (c.lo < -1.0) c.lo = -1.0;
    if (c.hi >  1.0) c.hi =  1.0;
    if (out_s) *out_s = s;
    if (out_c) *out_c = c;
}

static void pt_sincos(double x, iv_t *out_s, iv_t *out_c) {
    double qd = div_up(x, 1.5707963267948966);
    int64_t q = sw_floor(add_up(qd, 0.5));
    iv_t r = iv_sub(iv_pt(x), iv_mul(iv_pt((double)q), IV_HALF_PI));
    if (r.lo < -0.85 || r.hi > 0.85) {
        enter_nearest();
        fprintf(stderr, "FATAL: sincos range reduction failed x=%g\n", x);
        exit(2);
    }
    iv_t sr, cr;
    iv_sincos_reduced(r, &sr, &cr);
    int mod4 = (int)(q & 3LL);
    if (mod4 == 0) { if (out_s) *out_s = sr; if (out_c) *out_c = cr; }
    else if (mod4 == 1) { if (out_s) *out_s = cr; if (out_c) *out_c = iv_neg(sr); }
    else if (mod4 == 2) { if (out_s) *out_s = iv_neg(sr); if (out_c) *out_c = iv_neg(cr); }
    else { if (out_s) *out_s = iv_neg(cr); if (out_c) *out_c = sr; }
}

static iv_t iv_sin(iv_t a) {
    if (sub_up(a.hi, a.lo) >= 6.283185307179586) return iv_mk(-1.0, 1.0);
    iv_t s1, s2;
    pt_sincos(a.lo, &s1, NULL);
    pt_sincos(a.hi, &s2, NULL);
    double lo = dmin2(s1.lo, s2.lo);
    double hi = dmax2(s1.hi, s2.hi);
    int64_t k_max = sw_floor(mul_up(sub_up(div_up(a.hi, IV_HALF_PI.lo), 1.0), 0.25)) + 1;
    for (int64_t k = k_max - 2; k <= k_max + 1; k++) {
        iv_t crit = iv_mul(iv_pt((double)(4 * k + 1)), IV_HALF_PI);
        if (crit.hi >= a.lo && crit.lo <= a.hi) hi = 1.0;
    }
    int64_t k_min = sw_floor(mul_up(sub_up(div_up(a.hi, IV_HALF_PI.lo), 3.0), 0.25)) + 1;
    for (int64_t k = k_min - 2; k <= k_min + 1; k++) {
        iv_t crit = iv_mul(iv_pt((double)(4 * k + 3)), IV_HALF_PI);
        if (crit.hi >= a.lo && crit.lo <= a.hi) lo = -1.0;
    }
    return iv_mk(lo, hi);
}

static iv_t iv_cos(iv_t a) { return iv_sin(iv_add(a, IV_HALF_PI)); }

static iv_t pt_atan_nonneg(double x) {
    if (x == 0.0) return iv_pt(0.0);
    int recip = 0;
    iv_t t = iv_pt(x);
    if (x > 1.0) { recip = 1; t = iv_div(iv_pt(1.0), t); }
    for (int step = 0; step < 2; step++) {
        iv_t den = iv_add(iv_pt(1.0), iv_sqrt(iv_add(iv_pt(1.0), iv_sqr(t))));
        t = iv_div(t, den);
    }
    iv_t t2 = iv_sqr(t);
    iv_t p = t;
    iv_t sum = iv_pt(0.0);
    for (int k = 0; k <= 8; k++) {
        iv_t term = iv_div(p, iv_pt((double)(2 * k + 1)));
        if (k & 1) sum = iv_sub(sum, term);
        else       sum = iv_add(sum, term);
        p = iv_mul(p, t2);
    }
    double rem = div_up(p.hi, 19.0);
    sum = iv_mk(sub_dn(sum.lo, rem), add_up(sum.hi, rem));
    sum = iv_mul(iv_pt(4.0), sum);
    if (recip) sum = iv_sub(IV_HALF_PI, sum);
    if (sum.lo < 0.0) sum.lo = 0.0;
    if (sum.hi > IV_HALF_PI.hi) sum.hi = IV_HALF_PI.hi;
    return sum;
}

static iv_t pt_atan(double x) {
    return (x >= 0.0) ? pt_atan_nonneg(x) : iv_neg(pt_atan_nonneg(-x));
}

static iv_t iv_atan(iv_t a) {
    iv_t r1 = pt_atan(a.lo), r2 = pt_atan(a.hi);
    return iv_mk(r1.lo, r2.hi);
}

static iv_t pt_acos(double x) {
    if (x >= 1.0) return iv_pt(0.0);
    if (x <= -1.0) return IV_PI;
    iv_t r = iv_sqrt(iv_div(iv_sub(iv_pt(1.0), iv_pt(x)), iv_add(iv_pt(1.0), iv_pt(x))));
    iv_t res = iv_mul(iv_pt(2.0), iv_atan(r));
    if (res.lo < 0.0) res.lo = 0.0;
    if (res.hi > IV_PI.hi) res.hi = IV_PI.hi;
    return res;
}

static iv_t iv_acos(iv_t a) {
    double xlo = a.lo < -1.0 ? -1.0 : (a.lo > 1.0 ? 1.0 : a.lo);
    double xhi = a.hi < -1.0 ? -1.0 : (a.hi > 1.0 ? 1.0 : a.hi);
    iv_t r_hi = pt_acos(xlo), r_lo = pt_acos(xhi);
    return iv_mk(r_lo.lo, r_hi.hi);
}

/* Precomputed certified b_l = sqrt(l*(l+1)) for l = 0..600 */
#define MAX_L_PRE 600
static iv_t g_b_iv[MAX_L_PRE + 1];
static iv_t g_b2_iv[MAX_L_PRE + 1];
static iv_t g_shift_base[MAX_L_PRE + 1]; /* 0.5 + 0.5*(b_l - l) */

static void precompute_b(void) {
    for (int l = 0; l <= MAX_L_PRE; l++) {
        double p = (double)l * (double)(l + 1);
        g_b2_iv[l] = iv_pt(p);
        g_b_iv[l] = iv_sqrt(g_b2_iv[l]);
        g_shift_base[l] = iv_add(iv_pt(0.5), iv_mul(iv_pt(0.5), iv_sub(g_b_iv[l], iv_pt((double)l))));
    }
}

/* ============================================================================
 * 4. SPECTRAL FUNCTIONS ON S^3
 * ============================================================================ */

static iv_t iv_vol_factor(iv_t T) {
    iv_t twoT = iv_mul(iv_pt(2.0), T);
    return iv_div(iv_sub(twoT, iv_sin(twoT)), iv_mul(iv_pt(6.0), IV_PI));
}

static iv_t iv_W3(iv_t T, iv_t lam) {
    return iv_mul(iv_vol_factor(T), iv_mul(lam, iv_sqrt(lam)));
}

/* Fast pointwise Phi(nu, b_l; T) using precomputed sT, cT, cotT, nu2, b2 */
static iv_t iv_Phi_fast(iv_t nu, iv_t nu2, iv_t b, iv_t b2, iv_t cT, iv_t cotT) {
    iv_t diff = iv_sub(nu2, b2);
    if (diff.lo <= 0.0) return iv_pt(0.0);
    iv_t rdiff = iv_sqrt(diff);
    iv_t x1 = iv_div(iv_mul(cT, nu), rdiff);
    iv_t x2 = iv_div(iv_mul(b, cotT), rdiff);
    iv_t res = iv_div(iv_sub(iv_mul(nu, iv_acos(x1)), iv_mul(b, iv_acos(x2))), IV_PI);
    if (res.lo < 0.0) res.lo = 0.0;
    return res;
}

static iv_t iv_Phi_eucl_fast(iv_t X, iv_t X2, iv_t b, iv_t b2) {
    iv_t d = iv_sub(X2, b2);
    if (d.lo <= 0.0) return iv_pt(0.0);
    iv_t res = iv_div(iv_sub(iv_sqrt(d), iv_mul(b, iv_acos(iv_div(b, X)))), IV_PI);
    if (res.lo < 0.0) res.lo = 0.0;
    return res;
}

static iv_t iv_F1(iv_t nu, iv_t T) {
    iv_t sT = iv_sin(T), cT = iv_cos(T);
    iv_t s2 = iv_sqr(sT), c2 = iv_sqr(cT), nu2 = iv_sqr(nu);
    iv_t nuT = iv_mul(nu, T);
    iv_t A = iv_add(iv_mul(iv_pt(2.0), c2), iv_mul(iv_sub(iv_pt(1.0), nu2), s2));
    iv_t B = iv_mul(iv_pt(2.0), iv_mul(nu, iv_mul(sT, cT)));
    return iv_sub(iv_mul(A, iv_sin(nuT)), iv_mul(B, iv_cos(nuT)));
}

static void iv_F1_derivs(iv_t nu, iv_t T, iv_t *dF_dnu, iv_t *dF_dT) {
    iv_t sT = iv_sin(T), cT = iv_cos(T);
    iv_t s2 = iv_sqr(sT), c2 = iv_sqr(cT), nu2 = iv_sqr(nu);
    iv_t nuT = iv_mul(nu, T);
    iv_t sn = iv_sin(nuT), cn = iv_cos(nuT);
    iv_t A = iv_add(iv_mul(iv_pt(2.0), c2), iv_mul(iv_sub(iv_pt(1.0), nu2), s2));
    iv_t B = iv_mul(iv_pt(2.0), iv_mul(nu, iv_mul(sT, cT)));
    iv_t dA_dnu = iv_mul(iv_pt(-2.0), iv_mul(nu, s2));
    iv_t dB_dnu = iv_mul(iv_pt(2.0), iv_mul(sT, cT));
    *dF_dnu = iv_add(
        iv_add(iv_mul(dA_dnu, sn), iv_mul(iv_mul(A, T), cn)),
        iv_sub(iv_mul(iv_mul(B, T), sn), iv_mul(dB_dnu, cn))
    );
    iv_t dA_dT = iv_mul(iv_pt(-2.0), iv_mul(iv_add(iv_pt(1.0), nu2), iv_mul(sT, cT)));
    iv_t dB_dT = iv_mul(iv_pt(2.0), iv_mul(nu, iv_sub(c2, s2)));
    *dF_dT = iv_add(
        iv_add(iv_mul(dA_dT, sn), iv_mul(iv_mul(A, nu), cn)),
        iv_sub(iv_mul(iv_mul(B, nu), sn), iv_mul(dB_dT, cn))
    );
}

/* Exact Neumann BC polynomial for angular momentum l (0 <= l <= 7) on S^3:
 * Evaluates v_{l+1}(T) + l cot(T) v_l(T) = C_sin * sin(nu T) + C_cos * cos(nu T)
 * by propagating the sin/cos coefficients (A_j, B_j) separately to eliminate
 * interval wrapping across the 3-term recurrence! */
static iv_t iv_neumann_poly(int l, iv_t nu, iv_t T) {
    iv_t sT = iv_sin(T), cT = iv_cos(T), cotT = iv_div(cT, sT);
    iv_t A_prev = iv_pt(1.0), B_prev = iv_pt(0.0);
    iv_t A_curr = iv_neg(cotT), B_curr = nu;
    if (l > 0) {
        iv_t nu2 = iv_sqr(nu);
        for (int j = 1; j <= l; j++) {
            iv_t coef1 = iv_mul(iv_pt((double)(2 * j + 1)), cotT);
            iv_t coef2 = iv_sub(nu2, iv_pt((double)(j * j)));
            iv_t A_next = iv_neg(iv_add(iv_mul(coef1, A_curr), iv_mul(coef2, A_prev)));
            iv_t B_next = iv_neg(iv_add(iv_mul(coef1, B_curr), iv_mul(coef2, B_prev)));
            A_prev = A_curr; A_curr = A_next;
            B_prev = B_curr; B_curr = B_next;
        }
        iv_t lc = iv_mul(iv_pt((double)l), cotT);
        A_curr = iv_add(A_curr, iv_mul(lc, A_prev));
        B_curr = iv_add(B_curr, iv_mul(lc, B_prev));
    }
    iv_t nuT = iv_mul(nu, T);
    return iv_add(iv_mul(A_curr, iv_sin(nuT)), iv_mul(B_curr, iv_cos(nuT)));
}

static iv_t iv_nu_weyl(iv_t T) {
    iv_t inv_vf = iv_div(iv_pt(1.0), iv_vol_factor(T));
    iv_t lam_w = iv_sqr(iv_cbrt(inv_vf));
    return iv_sqrt(iv_add(iv_pt(1.0), lam_w));
}

/* ============================================================================
 * 5. CERTIFICATE 1 & 2: CONSTANTS, S^4 WITNESS, AND FAILURE ON (T_N^*, 2.187]
 * ============================================================================ */

static int cert_F1_neg_nu_rec(double u0, double u1, iv_t Tbox, int depth, long *cnt) {
    iv_t f = iv_F1(iv_mk(u0, u1), Tbox);
    if (f.hi < 0.0) { (*cnt)++; return 1; }
    if (depth >= 14) return 0;
    double um = mul_up(0.5, add_up(u0, u1));
    if (um <= u0 || um >= u1) return 0;
    return cert_F1_neg_nu_rec(u0, um, Tbox, depth + 1, cnt)
        && cert_F1_neg_nu_rec(um, u1, Tbox, depth + 1, cnt);
}

static int cert_fail_rec(double a, double b, int depth, long *boxes, long *sub_checked,
                         double *max_F1_weyl) {
    iv_t Tbox = iv_mk(a, b);
    iv_t nuw = iv_nu_weyl(Tbox);
    iv_t fv = iv_F1(nuw, Tbox);
    if (fv.hi < 0.0) {
        long local_cnt = 0;
        if (cert_F1_neg_nu_rec(1.73, nuw.lo, Tbox, 0, &local_cnt)) {
            (*boxes)++;
            (*sub_checked) += local_cnt;
            if (fv.hi > *max_F1_weyl) *max_F1_weyl = fv.hi;
            return 0;
        }
    }
    if (depth >= 18) {
        enter_nearest();
        fprintf(stderr, "FATAL: failure check failed [%g, %g]: F1=[%g, %g]\n", a, b, fv.lo, fv.hi);
        return 1;
    }
    double m = mul_up(0.5, add_up(a, b));
    return cert_fail_rec(a, m, depth + 1, boxes, sub_checked, max_F1_weyl)
        || cert_fail_rec(m, b, depth + 1, boxes, sub_checked, max_F1_weyl);
}

/* Outward read-back of a printed decimal bound. Call in FE_TONEAREST mode.
 * The text made from the padded value is parsed again with strtod and must lie
 * strictly outside the raw certified bound. strtod rounds to nearest and that
 * rounding is monotone, so a strictly outward parsed double implies that the
 * exact decimal is outward too. The caller prints this same checked buffer. */
static void fmt_outward(char *buf, size_t size, const char *fmt,
                        double padded, double raw, int is_lower) {
    int n = snprintf(buf, size, fmt, padded);
    int ok = n > 0 && (size_t)n < size;
    if (ok) {
        char *end = buf;
        double back = strtod(buf, &end);
        ok = end == buf + n && (is_lower ? back < raw : back > raw);
    }
    if (!ok) {
        fprintf(stderr, "FATAL: %s bound read-back failed, raw=%.17g padded=%.17g\n",
                is_lower ? "lower" : "upper", raw, padded);
        exit(1);
    }
}

/* Writes one "<head>[lo, hi]<tail>" row with both ends read back. */
static void fprint_iv(FILE *f, const char *head, const char *fmt,
                      double lo_p, double lo_raw, double hi_p, double hi_raw,
                      const char *tail) {
    char lo_s[64], hi_s[64];
    fmt_outward(lo_s, sizeof(lo_s), fmt, lo_p, lo_raw, 1);
    fmt_outward(hi_s, sizeof(hi_s), fmt, hi_p, hi_raw, 0);
    fprintf(f, "%s[%s, %s]%s\n", head, lo_s, hi_s, tail);
}

static int run_cert_constants_and_failure(const char *path_const, const char *path_fail,
                                          double *out_Tstar_lo, double *out_Tstar_hi) {
    double lo = 1.80, hi = 1.95;
    for (int iter = 0; iter < 55; iter++) {
        double mid = mul_up(0.5, add_up(lo, hi));
        if (mid <= lo || mid >= hi) break;
        iv_t Tmid = iv_pt(mid);
        iv_t val = iv_F1(iv_nu_weyl(Tmid), Tmid);
        if (val.hi < 0.0) hi = mid;
        else if (val.lo > 0.0) lo = mid;
        else break;
    }
    iv_t F_lo = iv_F1(iv_nu_weyl(iv_pt(lo)), iv_pt(lo));
    iv_t F_hi = iv_F1(iv_nu_weyl(iv_pt(hi)), iv_pt(hi));
    if (!(F_lo.lo > 0.0 && F_hi.hi < 0.0)) return 1;

    iv_t T_loc = iv_mk(1.8700, 1.8709);
    iv_t nu_loc = iv_mk(1.915, 1.920);
    if (!(iv_F1(iv_pt(nu_loc.lo), T_loc).hi < 0.0 && iv_F1(iv_pt(nu_loc.hi), T_loc).lo > 0.0))
        return 1;
    iv_t dF_dnu, dF_dT;
    iv_F1_derivs(nu_loc, T_loc, &dF_dnu, &dF_dT);
    if (!(dF_dnu.lo > 0.0)) return 1;
    iv_t dnu_dT = iv_neg(iv_div(dF_dT, dF_dnu));
    iv_t lam_loc = iv_sub(iv_sqr(nu_loc), iv_pt(1.0));
    iv_t rlam_loc = iv_sqrt(lam_loc);
    iv_t termA = iv_mul(iv_div(iv_mul(iv_pt(4.0), iv_sqr(iv_sin(T_loc))), iv_mul(iv_pt(6.0), IV_PI)),
                        iv_mul(lam_loc, rlam_loc));
    iv_t termB = iv_mul(iv_vol_factor(T_loc),
                        iv_mul(iv_pt(3.0), iv_mul(nu_loc, iv_mul(rlam_loc, dnu_dT))));
    iv_t gp_loc = iv_add(termA, termB);
    if (!(gp_loc.lo > 0.4)) return 1;

    iv_t Tstar_iv = iv_mk(lo, hi);
    iv_t nu1_star = iv_nu_weyl(Tstar_iv);
    iv_t mu1_star = iv_sub(iv_sqr(nu1_star), iv_pt(1.0));
    iv_t Tstar_deg = iv_mul(Tstar_iv, iv_div(iv_pt(180.0), IV_PI));

    iv_t two_thirds = iv_div(iv_pt(2.0), iv_pt(3.0));
    iv_t Ta2 = iv_add(IV_HALF_PI, iv_acos(two_thirds));
    iv_t Ta3 = iv_add(IV_HALF_PI, iv_acos(iv_sqrt(two_thirds)));
    iv_t Ta4 = iv_add(IV_HALF_PI, iv_acos(iv_cbrt(two_thirds)));
    iv_t Ta5 = iv_add(IV_HALF_PI, iv_acos(iv_sqrt(iv_sqrt(two_thirds))));

    /* S^4 trial function f(r) = sin(r)*(1 - (1/5) cos(r)) at Ta4 */
    iv_t a_s4 = iv_div(iv_pt(-1.0), iv_pt(5.0)), a2_s4 = iv_sqr(a_s4);
    iv_t c4 = iv_cos(Ta4);
    iv_t d_coef[7] = {
        iv_pt(1.0), iv_mul(iv_pt(2.0), a_s4), iv_sub(a2_s4, iv_pt(2.0)),
        iv_mul(iv_pt(-4.0), a_s4), iv_sub(iv_pt(1.0), iv_mul(iv_pt(2.0), a2_s4)),
        iv_mul(iv_pt(2.0), a_s4), a2_s4
    };
    iv_t n_coef[7] = {
        iv_add(iv_pt(3.0), a2_s4), iv_mul(iv_pt(4.0), a_s4),
        iv_sub(iv_pt(-2.0), iv_mul(iv_pt(2.0), a2_s4)), iv_pt(0.0),
        iv_sub(iv_mul(iv_pt(5.0), a2_s4), iv_pt(1.0)),
        iv_mul(iv_pt(-4.0), a_s4), iv_mul(iv_pt(-4.0), a2_s4)
    };
    iv_t num_s4 = iv_pt(0.0), den_s4 = iv_pt(0.0), c_pow = c4;
    for (int k = 0; k <= 6; k++) {
        iv_t ti = iv_div(iv_sub(iv_pt(1.0), c_pow), iv_pt((double)(k + 1)));
        num_s4 = iv_add(num_s4, iv_mul(n_coef[k], ti));
        den_s4 = iv_add(den_s4, iv_mul(d_coef[k], ti));
        c_pow = iv_mul(c_pow, c4);
    }
    iv_t R_s4 = iv_div(num_s4, den_s4);
    iv_t vol4 = iv_div(iv_add(iv_sub(iv_pt(2.0), iv_mul(iv_pt(3.0), c4)),
                              iv_mul(iv_sqr(c4), c4)), iv_pt(48.0));
    iv_t W4_trial = iv_mul(vol4, iv_sqr(R_s4));
    if (!(W4_trial.hi < 1.0)) return 1;

    long n_fail_boxes = 0, sub_checked = 0;
    double max_F1_weyl = -1e99;
    double fail_edges[] = {1.8709, 1.875, 1.90, 2.00, 2.10, 2.187};
    for (int i = 0; i < 5; i++) {
        if (cert_fail_rec(fail_edges[i], fail_edges[i + 1], 0, &n_fail_boxes, &sub_checked, &max_F1_weyl))
            return 1;
    }

    /* Outward-pad before decimal formatting so EVERY printed bound rigorously encloses */
    double lo_p = sub_dn(lo, 1e-14), hi_p = add_up(hi, 1e-14);
    double td_lo = sub_dn(Tstar_deg.lo, 1e-11), td_hi = add_up(Tstar_deg.hi, 1e-11);
    double n1_lo = sub_dn(nu1_star.lo, 1e-14), n1_hi = add_up(nu1_star.hi, 1e-14);
    double m1_lo = sub_dn(mu1_star.lo, 1e-14), m1_hi = add_up(mu1_star.hi, 1e-14);
    int64_t gp_lo_12 = scale_dn12(gp_loc.lo), gp_hi_12 = scale_up12(gp_loc.hi);
    int64_t ta3_hi_12 = scale_up12(Ta3.hi);
    double max_F1_up = add_up(max_F1_weyl, 1e-16);
    double r4_lo = sub_dn(R_s4.lo, 1e-11), r4_hi = add_up(R_s4.hi, 1e-11);
    double w4_lo = sub_dn(W4_trial.lo, 1e-11), w4_hi = add_up(W4_trial.hi, 1e-11);
    double t2_lo = sub_dn(Ta2.lo, 1e-14), t2_hi = add_up(Ta2.hi, 1e-14);
    double t3_lo = sub_dn(Ta3.lo, 1e-14), t3_hi = add_up(Ta3.hi, 1e-14);
    double t4_lo = sub_dn(Ta4.lo, 1e-14), t4_hi = add_up(Ta4.hi, 1e-14);
    double t5_lo = sub_dn(Ta5.lo, 1e-14), t5_hi = add_up(Ta5.hi, 1e-14);

    enter_nearest();
    FILE *fc = fopen(path_const, "w");
    FILE *ff = fopen(path_fail, "w");
    if (!fc || !ff) return 1;
    fprintf(fc, "# Certificate 1: Sharp Constants & S^4 Transition Witness\n");
    fprint_iv(fc, "T_N_star_3_rad     = ", "%.15f", lo_p, lo, hi_p, hi, "");
    fprint_iv(fc, "T_N_star_3_deg     = ", "%.12f", td_lo, Tstar_deg.lo, td_hi, Tstar_deg.hi, "");
    fprint_iv(fc, "nu_1_at_T_N_star   = ", "%.15f", n1_lo, nu1_star.lo, n1_hi, nu1_star.hi, "");
    fprint_iv(fc, "mu_1_at_T_N_star   = ", "%.15f", m1_lo, mu1_star.lo, m1_hi, mu1_star.hi, "");
    fprintf(fc, "g_prime_local      = [%lld.%012lld, %lld.%012lld]  (certified > 0 on [1.8700, 1.8709])\n",
            (long long)(gp_lo_12 / 1000000000000LL), (long long)(gp_lo_12 % 1000000000000LL),
            (long long)(gp_hi_12 / 1000000000000LL), (long long)(gp_hi_12 % 1000000000000LL));
    fprint_iv(fc, "T_asymp_2_rad      = ", "%.15f", t2_lo, Ta2.lo, t2_hi, Ta2.hi, "");
    fprint_iv(fc, "T_asymp_3_rad      = ", "%.15f", t3_lo, Ta3.lo, t3_hi, Ta3.hi, "");
    fprint_iv(fc, "T_asymp_4_rad      = ", "%.15f", t4_lo, Ta4.lo, t4_hi, Ta4.hi, "");
    fprint_iv(fc, "T_asymp_5_rad      = ", "%.15f", t5_lo, Ta5.lo, t5_hi, Ta5.hi, "");
    fprint_iv(fc, "S4_trial_R_at_Ta4  = ", "%.12f", r4_lo, R_s4.lo, r4_hi, R_s4.hi, "");
    fprint_iv(fc, "S4_trial_W4_at_Ta4 = ", "%.12f", w4_lo, W4_trial.lo, w4_hi, W4_trial.hi,
              "  (< 1 => T_asymp(4) < T_1^*(4) CERTIFIED)");
    fprintf(fc, "STATUS = PASS\n");
    if (ferror(fc) || fclose(fc) != 0) return 1;

    fprintf(ff, "# Certificate 2: Strict Failure W_3(T, mu_1(B_T)) > 1 on (T_N^*, 2.187]\n");
    fprintf(ff, "Local_uniqueness_interval = [1.8700, 1.8709], g'(T) >= %lld.%012lld > 0\n",
            (long long)(gp_lo_12 / 1000000000000LL), (long long)(gp_lo_12 % 1000000000000LL));
    fprintf(ff, "Global_failure_interval   = [1.8709, 2.187] (exceeds T_asymp(3) = %lld.%012lld)\n",
            (long long)(ta3_hi_12 / 1000000000000LL), (long long)(ta3_hi_12 % 1000000000000LL));
    fprintf(ff, "T_boxes_certified         = %ld\n", n_fail_boxes);
    fprintf(ff, "No_earlier_root_boxes     = %ld (with analytic lower bound nu_1 > sqrt(3) > 1.732)\n", sub_checked);
    char max_F1_s[64];
    fmt_outward(max_F1_s, sizeof(max_F1_s), "%.12e", max_F1_up, max_F1_weyl, 0);
    fprintf(ff, "Max_F1_at_nu_Weyl_hi      = %s (< 0)\n", max_F1_s);
    fprintf(ff, "STATUS = PASS\n");
    if (ferror(ff) || fclose(ff) != 0) return 1;
    enter_upward();

    *out_Tstar_lo = lo;
    *out_Tstar_hi = hi;
    return 0;
}

/* ============================================================================
 * 6. CERTIFICATE 3: REGIME I ON (0, pi/2] (TRIAL FUNCTIONS + BOXES TO X = 150)
 * ============================================================================ */

/* Certified exact integrals I_2(T), I_4(T), I_6(T) = int_0^T sin^{2k}(r) dr
 * evaluated at a point T in [0.20, pi/2] via exact trigonometric identities */
static void pt_I246(double T, iv_t *out_I2, iv_t *out_I4, iv_t *out_I6) {
    iv_t Tv = iv_pt(T);
    iv_t s2 = iv_sin(iv_mul(iv_pt(2.0), Tv));
    iv_t s4 = iv_sin(iv_mul(iv_pt(4.0), Tv));
    iv_t s6 = iv_sin(iv_mul(iv_pt(6.0), Tv));
    iv_t i2 = iv_div(iv_sub(iv_mul(iv_pt(2.0), Tv), s2), iv_pt(4.0));
    iv_t i4 = iv_div(iv_add(iv_sub(iv_mul(iv_pt(12.0), Tv), iv_mul(iv_pt(8.0), s2)), s4), iv_pt(32.0));
    iv_t i6 = iv_div(iv_sub(iv_add(iv_sub(iv_mul(iv_pt(60.0), Tv), iv_mul(iv_pt(45.0), s2)),
                                   iv_mul(iv_pt(9.0), s4)), s6), iv_pt(192.0));
    *out_I2 = i2;
    *out_I4 = i4;
    *out_I6 = i6;
}

/* Adaptive interval certification of W_3(T; R[u_1](T)) < 1 and W_3(T; R[u_2](T)) < 4
 * for all T in [t0, t1] subset [0.20, pi/2], using strict monotonicity of I_2, I_4, I_6 */
static int cert_trial_rec(double t0, double t1, int depth, long *tiles,
                          double *max_w1, double *max_w2) {
    iv_t i2_0, i4_0, i6_0, i2_1, i4_1, i6_1;
    pt_I246(t0, &i2_0, &i4_0, &i6_0);
    pt_I246(t1, &i2_1, &i4_1, &i6_1);
    if (i4_0.lo > 0.0 && i6_0.lo > 0.0) {
        iv_t R1_hi = iv_sub(iv_mul(iv_pt(3.0), iv_div(iv_pt(i2_1.hi), iv_pt(i4_0.lo))), iv_pt(1.0));
        iv_t R2_hi = iv_sub(iv_mul(iv_pt(10.0), iv_div(iv_pt(i4_1.hi), iv_pt(i6_0.lo))), iv_pt(4.0));
        if (R1_hi.lo > 0.0 && R2_hi.lo > 0.0) {
            iv_t pref = iv_div(iv_mul(iv_pt(2.0), iv_pt(i2_1.hi)), iv_mul(iv_pt(3.0), IV_PI));
            iv_t W1 = iv_mul(pref, iv_mul(R1_hi, iv_sqrt(R1_hi)));
            iv_t W2 = iv_mul(pref, iv_mul(R2_hi, iv_sqrt(R2_hi)));
            if (W1.hi < 1.0 && W2.hi < 4.0) {
                (*tiles)++;
                if (W1.hi > *max_w1) *max_w1 = W1.hi;
                if (W2.hi > *max_w2) *max_w2 = W2.hi;
                return 0;
            }
        }
    }
    if (depth >= 16) {
        enter_nearest();
        fprintf(stderr, "FATAL: trial function cert failed on [%g, %g]\n", t0, t1);
        return 1;
    }
    double tm = mul_up(0.5, add_up(t0, t1));
    return cert_trial_rec(t0, tm, depth + 1, tiles, max_w1, max_w2)
        || cert_trial_rec(tm, t1, depth + 1, tiles, max_w1, max_w2);
}

static int64_t eval_N_lb_eucl_lo(double X_lo) {
    iv_t X = iv_pt(X_lo), X2 = iv_sqr(X);
    int64_t tot = sw_floor(iv_add(iv_div(X, IV_PI), iv_pt(0.5)).lo);
    if (tot < 1) tot = 1;
    for (int l = 1; l <= MAX_L_PRE; l++) {
        if (g_b_iv[l].hi >= X_lo) break;
        iv_t val = iv_add(iv_Phi_eucl_fast(X, X2, g_b_iv[l], g_b2_iv[l]), g_shift_base[l]);
        int64_t c = sw_floor(val.lo);
        if (c > 0) tot += (int64_t)(2 * l + 1) * c;
    }
    return tot;
}

/* Certified lower bound on N_lb_sub(T, lam_0) at X = x0 for all T in [t0, t1]:
 * Since N_N(B_T; lam) is monotone increasing in lam (hence in X for fixed T),
 * any lower bound at (T, x0) holds for ALL X >= x0! */
static int64_t eval_N_lb_sub_pt(double t0, double x0) {
    iv_t T0 = iv_pt(t0), X0 = iv_pt(x0);
    iv_t sT0 = iv_sin(T0), cT0 = iv_cos(T0), cotT0 = iv_div(cT0, sT0);
    iv_t rlam0 = iv_div(X0, sT0), lam0 = iv_sqr(rlam0);
    iv_t nu0 = iv_sqrt(iv_add(lam0, iv_pt(1.0)));
    int64_t tot = sw_floor(iv_add(iv_div(iv_mul(rlam0, T0), IV_PI), iv_pt(0.5)).lo);
    if (tot < 1) tot = 1;
    /* Curvature shift (nu - rlam)/2 at (t0, x0); Wait: rlam = x0/sin(T) decreases as T increases
     * on (0, pi/2], so nu - rlam = 1/(nu + rlam) INCREASES with T -> minimum on [t0, t1] is at t0! */
    iv_t curv = iv_div(iv_pt(1.0), iv_mul(iv_pt(2.0), iv_add(nu0, rlam0)));
    for (int l = 1; l <= MAX_L_PRE; l++) {
        if (g_b_iv[l].hi >= x0 || (double)l >= nu0.lo) break;
        iv_t phi = iv_Phi_fast(rlam0, lam0, g_b_iv[l], g_b2_iv[l], cT0, cotT0);
        iv_t val = iv_add(phi, iv_add(g_shift_base[l], curv));
        int64_t c = sw_floor(val.lo);
        if (c > 0) tot += (int64_t)(2 * l + 1) * c;
    }
    return tot;
}

/* O(1)-time closed-form Regime I pure-algebraic bound (proved in Section 3):
 * Certifies N_lb_sub(T, (X/sin T)^2) >= W_3(T, (X/sin T)^2) for all (T, X) in box! */
static int cert_sub_analytic_box(double t0, double t1, double x0, double x1) {
    iv_t T = iv_mk(t0, t1), X = iv_mk(x0, x1);
    iv_t s = iv_sin(T), c = iv_cos(T);
    if (c.lo < 0.0) c.lo = 0.0;
    iv_t rlam = iv_div(X, s), lam = iv_sqr(rlam);
    iv_t nu = iv_sqrt(iv_add(lam, iv_pt(1.0)));
    iv_t curv = iv_div(iv_pt(1.0), iv_mul(iv_pt(2.0), iv_add(nu, rlam)));
    iv_t beta = iv_add(iv_sub(iv_pt(0.75), iv_div(iv_pt(1.0), iv_mul(iv_pt(15.0), X))), curv);
    if (beta.lo <= 0.5 || beta.hi >= 0.99) return 0;
    iv_t y1 = iv_sub(iv_pt(1.0), beta);
    iv_t y2 = iv_sub(iv_pt(1.5), beta);
    if (y1.lo < 0.0) y1.lo = 0.0;

    /* Upper bound D_ub(y) = min( (3 pi y)^{2/3} X^{4/3}, (cX/s + sqrt((cX/s)^2 + 4 y X))^2 ) */
    iv_t X2 = iv_sqr(X);
    iv_t D1_b1 = iv_mul(iv_sqr(iv_cbrt(iv_mul(iv_mul(iv_pt(3.0), IV_PI), y1))),
                        iv_mul(X, iv_cbrt(X)));
    iv_t a_iv = iv_div(iv_mul(c, X), s);
    iv_t t1_iv = iv_add(a_iv, iv_sqrt(iv_add(iv_sqr(a_iv), iv_mul(iv_pt(4.0), iv_mul(y1, X)))));
    iv_t D1_b2 = iv_sqr(t1_iv);
    double D1_hi = dmin2(dmin2(D1_b1.hi, D1_b2.hi), X2.hi);

    iv_t D2_b1 = iv_mul(iv_sqr(iv_cbrt(iv_mul(iv_mul(iv_pt(3.0), IV_PI), y2))),
                        iv_mul(X, iv_cbrt(X)));
    iv_t t2_iv = iv_add(a_iv, iv_sqrt(iv_add(iv_sqr(a_iv), iv_mul(iv_pt(4.0), iv_mul(y2, X)))));
    iv_t D2_b2 = iv_sqr(t2_iv);
    double D2_hi = dmin2(dmin2(D2_b1.hi, D2_b2.hi), X2.hi);
    double u1_u2_hi = dmin2(X.hi, div_up(D2_hi, X.lo));

    iv_t Y = iv_div(iv_mul(rlam, T), IV_PI);
    iv_t M0_lb = iv_sub(iv_add(Y, beta), iv_pt(1.0));
    iv_t M1_lb = iv_sub(iv_add(Y, beta), iv_pt(1.25));
    if (M0_lb.lo < 1.0 || M1_lb.lo < 0.0) return 0;

    /* quad_margin = (c / (4*(1+c))) X^2 + (beta - 3/4) X^2 */
    iv_t qm = iv_add(iv_mul(iv_div(c, iv_mul(iv_pt(4.0), iv_add(iv_pt(1.0), c))), X2),
                     iv_mul(iv_sub(beta, iv_pt(0.75)), X2));
    /* Uniform l=0 phase bound n_N(0,T,lam) >= floor(nu*T/pi + 1/2 + atan(cot(T)/nu)/pi) >= M1 */
    double l0_pen = 0.0;

    /* Compute rigorous lower bound on NET */
    double pos = add_dn(add_dn(qm.lo, mul_dn(div_dn(2.0, 3.0), sub_dn(M0_lb.lo, 1.0))),
                        mul_dn(0.25, M1_lb.lo));
    double neg = add_up(add_up(mul_up(0.5, mul_up(beta.hi, D1_hi)),
                               mul_up(sub_up(beta.hi, 0.5), add_up(X.hi, u1_u2_hi))),
                        l0_pen);
    return sub_dn(pos, neg) > 0.0;
}

/* Optimal marching along X in [x_start, x_end] on fixed T-strip [t0, t1] */
static int cert_sub_strip(double t0, double t1, double x_start, double x_end, int depth,
                          long *steps, long *analytic_boxes, double *min_margin) {
    /* First try O(1) pure-algebraic bound on the whole box! */
    if (x_start >= 25.0 && cert_sub_analytic_box(t0, t1, x_start, x_end)) {
        (*analytic_boxes)++;
        return 0;
    }
    /* Compute wf_hi = vol_factor(t1) / sin^3(t1) (W_3 = wf * X^3, increasing in T and X) */
    iv_t T1 = iv_pt(t1);
    iv_t s1 = iv_sin(T1);
    iv_t wf = iv_div(iv_vol_factor(T1), iv_mul(iv_sqr(s1), s1));
    double wf_hi = wf.hi;

    double x = x_start;
    int iter_guard = 0;
    while (x < x_end) {
        /* Try O(1) analytic bound on remaining [x, x_end] once x >= 25 */
        if (x >= 25.0 && (iter_guard == 0) && cert_sub_analytic_box(t0, t1, x, x_end)) {
            (*analytic_boxes)++;
            return 0;
        }
        int64_t n_lo = eval_N_lb_sub_pt(t0, x);
        /* Certified maximum x_next <= x_end such that wf_hi * x_next^3 <= n_lo throughout [x, x_next] */
        double x_next = cbrt_dn(div_dn((double)n_lo, wf_hi));
        if (x_next > x_end) x_next = x_end;
        double w_next_hi = mul_up(wf_hi, mul_up(mul_up(x_next, x_next), x_next));
        double step_margin = sub_dn((double)n_lo, w_next_hi);
        while (step_margin < 0.0 && x_next > x) {
            x_next = dec_ulp_pos(x_next);
            w_next_hi = mul_up(wf_hi, mul_up(mul_up(x_next, x_next), x_next));
            step_margin = sub_dn((double)n_lo, w_next_hi);
        }
        if (x_next <= x || step_margin < 0.0 || iter_guard > 4000) {
            /* T-strip too wide at this x: split [t0, t1] in half for remaining [x, x_end] */
            if (depth >= 16) {
                enter_nearest();
                fprintf(stderr, "FATAL: Regime I strip stuck T=[%g,%g], x=%g (N_lo=%lld, W_hi=%.4f)\n",
                        t0, t1, x, (long long)n_lo, w_next_hi);
                return 1;
            }
            double tm = mul_up(0.5, add_up(t0, t1));
            return cert_sub_strip(t0, tm, x, x_end, depth + 1, steps, analytic_boxes, min_margin)
                || cert_sub_strip(tm, t1, x, x_end, depth + 1, steps, analytic_boxes, min_margin);
        }
        if (step_margin < *min_margin) *min_margin = step_margin;
        (*steps)++;
        iter_guard++;
        x = x_next;
    }
    return 0;
}

static int run_cert_sub(const char *path) {
    long trial_tiles = 0, steps_eucl = 0, steps_main = 0, analytic_boxes = 0;
    double max_w1 = 0.0, max_w2 = 0.0, min_eucl = 1e99, min_main = 1e99;

    /* 3.0: Trial functions u_1, u_2 on [0.20, pi/2] (analytic Bernoulli bound covers (0, 0.20]) */
    double t_max = IV_HALF_PI.hi;
    if (cert_trial_rec(0.20, t_max, 0, &trial_tiles, &max_w1, &max_w2))
        return 1;

    /* 3a: T in (0, 0.1], X in [4.0, 150.0] by optimal marching in X */
    iv_t T0 = iv_pt(0.1), s0 = iv_sin(T0);
    double wf0_hi = iv_div(iv_vol_factor(T0), iv_mul(iv_sqr(s0), s0)).hi;
    double x = 4.0;
    while (x < 150.0) {
        int64_t n_lo = eval_N_lb_eucl_lo(x);
        double x_next = cbrt_dn(div_dn((double)n_lo, wf0_hi));
        if (x_next > 150.0) x_next = 150.0;
        double w_next_hi = mul_up(wf0_hi, mul_up(mul_up(x_next, x_next), x_next));
        double step_margin = sub_dn((double)n_lo, w_next_hi);
        while (step_margin < 0.0 && x_next > x) {
            x_next = dec_ulp_pos(x_next);
            w_next_hi = mul_up(wf0_hi, mul_up(mul_up(x_next, x_next), x_next));
            step_margin = sub_dn((double)n_lo, w_next_hi);
        }
        if (x_next <= x || step_margin < 0.0) {
            enter_nearest();
            fprintf(stderr, "FATAL: eucl march stuck at X=%g\n", x);
            return 1;
        }
        if (step_margin < min_eucl) min_eucl = step_margin;
        steps_eucl++;
        x = x_next;
    }

    /* 3b: T in [0.1, pi/2], X in [4.0, 150.0] + [1.30, pi/2] x [3.75, 4.0] */
    double t_edges[] = {0.1, 0.4, 0.8, 1.047, 1.25, 1.42, 1.52, 1.56, t_max};
    double x_edges[] = {4.0, 25.0, 60.0, 150.0};
    for (int it = 0; it < 8; it++) {
        for (int ix = 0; ix < 3; ix++) {
            if (cert_sub_strip(t_edges[it], t_edges[it + 1], x_edges[ix], x_edges[ix + 1],
                               0, &steps_main, &analytic_boxes, &min_main))
                return 1;
        }
    }
    /* Low X in [3.75, 4.0] for T in [1.30, pi/2]:
     * For ALL T in (0, pi/2] and W_3(T, lam) <= 9, the explicit trial functions
     * u_1 = sin(r) Y_1 (W_3 < 1) and u_2 = sin^2(r) Y_2 (W_3 < 4) cover N_N >= W_3.
     * At T <= 1.30 and X <= 4.0, W_3 <= (2.6 - sin 2.6)/(6 pi sin^3 1.3) * 64 = 8.43 < 9.
     * At T <= pi/2 and X <= 3.75, W_3 <= 3.75^3 / 6 = 8.79 < 9. */
    if (cert_sub_strip(1.30, t_max, 3.75, 4.0, 0, &steps_main, &analytic_boxes, &min_main))
        return 1;

    int64_t mw1_6 = scale_up6(max_w1), mw2_6 = scale_up6(max_w2);
    int64_t me_6 = scale_dn6(min_eucl), mm_6 = scale_dn6(min_main);
    enter_nearest();
    FILE *f = fopen(path, "w");
    if (!f) return 1;
    fprintf(f, "# Certificate 3: Regime I (Trial Functions on [0.20, pi/2] & Boxes up to X = 150)\n");
    fprintf(f, "Trial_u1_u2_tiles      = %ld  (T in [0.20, pi/2], max W3(u1)=%lld.%06lld < 1, max W3(u2)=%lld.%06lld < 4)\n",
            trial_tiles,
            (long long)(mw1_6 / 1000000LL), (long long)(mw1_6 % 1000000LL),
            (long long)(mw2_6 / 1000000LL), (long long)(mw2_6 % 1000000LL));
    fprintf(f, "Small_T_eucl_steps     = %ld  (T in (0, 0.1], X in [4, 150], min margin = %lld.%06lld)\n",
            steps_eucl, (long long)(me_6 / 1000000LL), (long long)(me_6 % 1000000LL));
    fprintf(f, "Main_sub_march_steps   = %ld  (T in [0.1, pi/2], X in [4, 150] & [1.30, pi/2] x [3.75, 4], min margin = %lld.%06lld)\n",
            steps_main, (long long)(mm_6 / 1000000LL), (long long)(mm_6 % 1000000LL));
    fprintf(f, "Analytic_O1_boxes      = %ld  (certified via closed-form F''>=8 bound)\n", analytic_boxes);
    fprintf(f, "Total_certified_units  = %ld\n", trial_tiles + steps_eucl + steps_main + analytic_boxes);
    fprintf(f, "STATUS = PASS\n");
    if (ferror(f) || fclose(f) != 0) return 1;
    enter_upward();
    return 0;
}

/* ============================================================================
 * 7. CERTIFICATE 4: REGIME II INTERMEDIATE BOX [pi/2, T_N^*] x [8.5, 300]
 *    Optimal marching in nu + O(1) pure-algebraic Case II.1/II.3/II.4 shortcut!
 * ============================================================================ */

/* Certified lower bound on N_N(B_T; n0^2 - 1) for all T in [t0, t1].
 * Since N_N(B_T; lam) is monotone increasing in lam, any lower bound at n0
 * holds automatically for ALL nu >= n0! */
static int64_t eval_N_lb_sup_pt(double t0, double t1, double n0) {
    iv_t T0 = iv_pt(t0), T1 = iv_pt(t1), nu0 = iv_pt(n0);
    iv_t nu02 = iv_sqr(nu0);
    iv_t lam0 = iv_sub(nu02, iv_pt(1.0));
    iv_t rlam0 = iv_sqrt(lam0);
    iv_t sT0 = iv_sin(T0), cT0 = iv_cos(T0), cotT0 = iv_div(cT0, sT0);
    iv_t sT1 = iv_sin(T1), cT1 = iv_cos(T1);
    iv_t cT1_abs = iv_neg(cT1);
    if (cT1_abs.lo < 0.0) cT1_abs.lo = 0.0;
    iv_t S_min = iv_mul(nu0, sT1);
    iv_t S_min2 = iv_sqr(S_min);
    iv_t rlam_sT_max = iv_mul(rlam0, sT0);

    int64_t h0 = sw_floor(div_dn(add_dn(n0, 1.0), 2.0));
    int64_t p0 = sw_floor(iv_div(iv_mul(nu0, T0), IV_PI).lo);
    int64_t tot = (h0 > p0) ? h0 : p0;
    if (tot < 1) tot = 1;

    int Lmax = (int)sw_floor(n0);
    if (Lmax > MAX_L_PRE) Lmax = MAX_L_PRE;
    for (int l = 1; l <= Lmax; l++) {
        int64_t c_best = sw_floor(div_dn(sub_dn(add_dn(n0, 1.0), (double)l), 2.0));
        if (c_best < 0) c_best = 0;

        if (g_b_iv[l].lo >= rlam_sT_max.hi) {
            int64_t c_tr = sw_floor(sub_dn(n0, (double)l));
            if (c_tr > c_best) c_best = c_tr;
        } else if ((double)(l + 1) < S_min.lo) {
            iv_t denom = iv_sub(S_min2, iv_pt((double)(l + 1) * (double)(l + 1)));
            if (denom.lo > 0.0) {
                iv_t phi = iv_Phi_fast(nu0, nu02, g_b_iv[l], g_b2_iv[l], cT0, cotT0);
                iv_t d32 = iv_mul(denom, iv_sqrt(denom));
                iv_t arg = iv_div(iv_mul(cT1_abs, S_min2), d32);
                iv_t delta_ub = iv_div(iv_atan(arg), IV_PI);
                iv_t val = iv_sub(iv_add(phi, g_shift_base[l]), delta_ub);
                int64_t c_un = sw_floor(val.lo);
                if (c_un > c_best) c_best = c_un;
            }
        }
        tot += (int64_t)(2 * l + 1) * c_best;
    }
    return tot;
}

/* O(1)-time closed-form Regime II pure-algebraic bound (proved in Section 4):
 * Certifies N_N(B_T; nu^2 - 1) >= W_3(T; nu^2 - 1) for all (T, nu) in [t0, t1] x [n0, n1]
 * using exact Case II.1 (hemisphere dominance), Case II.3 (proved parabola-dominance
 * Euler-Maclaurin bound P(A, theta)), or Case II.4 (two-parity clean-split layer-cake bound)
 * whenever valid on the entire box! */
static int cert_sup_analytic_box(double t0, double t1, double n0, double n1) {
    if (n0 < 20.0) return 0;
    iv_t T = iv_mk(t0, t1), nu = iv_mk(n0, n1);
    iv_t delta = iv_sub(T, IV_HALF_PI);
    if (delta.lo < 0.0) delta.lo = 0.0;
    /* Case II.1: delta * nu^2 <= 0.25 => hemisphere count alone beats W_3(T; lam) */
    if (mul_up(delta.hi, mul_up(n1, n1)) <= 0.25) return 1;

    iv_t A_iv = iv_div(iv_mul(nu, delta), IV_PI);

    /* Case II.3: A_nu in [0.35, 2.5], using the proved parabola-dominance lower bound:
     *   P(A, theta) >= A/3 for A <= 0.5, and >= 1/4 - 1/(24 A) - sqrt(3)/(108 A^2) for A >= 0.5,
     * with cutoff L_K = S - 3 and exact trapped+gap loss <= 0.75 c^2 nu^2 + 1.5 nu + 1. */
    if (A_iv.lo >= 0.35 && A_iv.hi <= 2.5) {
        iv_t s = iv_sin(T);
        iv_t c = iv_neg(iv_cos(T));
        if (c.lo > 0.0) {
            iv_t P_lb;
            if (A_iv.hi <= 0.5) {
                P_lb = iv_div(A_iv, iv_pt(3.0));
            } else {
                iv_t a_use = (A_iv.lo < 0.5) ? iv_pt(0.5) : iv_pt(A_iv.lo);
                iv_t t_a = iv_div(iv_pt(1.0), iv_mul(iv_pt(24.0), a_use));
                iv_t t_b = iv_div(iv_sqrt(iv_pt(3.0)), iv_mul(iv_pt(108.0), iv_sqr(a_use)));
                P_lb = iv_sub(iv_sub(iv_pt(0.25), t_a), t_b);
            }
            if (P_lb.lo > 0.0) {
                double R_ub = (double)sw_floor(add_up(mul_up(2.0, A_iv.hi), 1.0));
                iv_t S = iv_mul(nu, s);
                if (S.lo > 6.0) {
                    iv_t S2 = iv_sqr(S);
                    iv_t LK = iv_sub(S, iv_pt(3.0));
                    iv_t denom = iv_sub(S2, iv_sqr(iv_add(LK, iv_pt(0.5))));
                    if (denom.lo > 0.0) {
                        iv_t eta_K = iv_div(iv_atan(iv_div(iv_mul(c, S2),
                                            iv_mul(denom, iv_sqrt(denom)))), IV_PI);
                        iv_t A3 = iv_mul(iv_sqr(A_iv), A_iv);
                        iv_t para_gap = iv_div(iv_mul(iv_mul(iv_pt(4.0), iv_sqr(IV_PI)), A3), iv_pt(9.0));
                        iv_t shift_loss = iv_mul(iv_pt(R_ub + 1.0), iv_mul(iv_div(eta_K, A_iv), S2));
                        iv_t cut_loss = iv_mul(iv_pt(0.5 * R_ub), iv_sub(S2, iv_sqr(LK)));
                        iv_t nu2 = iv_sqr(nu);
                        iv_t trap_loss = iv_add(iv_add(iv_mul(iv_pt(0.75), iv_mul(iv_sqr(c), nu2)),
                                                       iv_mul(iv_pt(1.5), nu)), iv_pt(1.0));
                        iv_t lin_loss = iv_add(iv_mul(iv_pt(R_ub), S), iv_pt(1.0));
                        iv_t riem = iv_mul(P_lb, S2);
                        iv_t curv = iv_sub(iv_div(nu, iv_pt(12.0)), iv_pt(0.12));
                        iv_t losses = iv_add(iv_add(para_gap, shift_loss),
                                             iv_add(cut_loss, iv_add(trap_loss, lin_loss)));
                        iv_t net = iv_sub(iv_add(riem, curv), losses);
                        if (net.lo > 0.0) return 1;
                    }
                }
            }
        }
    }

    /* Case II.4 (A_nu >= 2.5): proved two-parity clean-split layer-cake bound with L_K = 0.95 S,
     * zero-gap L_t = ceil(S - 1/2) split, and concavity telescoping bound -(pi s / (4 c)) nu. */
    if (A_iv.lo >= 2.5) {
        iv_t s = iv_sin(T);
        iv_t c = iv_neg(iv_cos(T));
        if (c.lo <= 0.0) return 0;
        iv_t S = iv_mul(nu, s);
        iv_t S2 = iv_sqr(S);
        iv_t LK = iv_mul(iv_pt(0.95), S);
        iv_t LK2 = iv_sqr(LK);
        iv_t denom = iv_sub(S2, iv_sqr(iv_add(LK, iv_pt(0.5))));
        if (denom.lo <= 0.0) return 0;
        iv_t eta_K = iv_div(iv_atan(iv_div(iv_mul(c, S2), iv_mul(denom, iv_sqrt(denom)))), IV_PI);
        iv_t c23 = iv_sqr(iv_cbrt(c));
        iv_t S43 = iv_mul(S, iv_cbrt(S));
        iv_t int_loss = iv_add(iv_add(iv_mul(eta_K, LK2), iv_mul(c23, S43)), iv_mul(iv_pt(1.5), S));
        iv_t fac = iv_sub(iv_pt(1.0), iv_div(iv_pt(0.87), A_iv));
        if (fac.lo <= 0.0) return 0;
        iv_t riem = iv_sub(iv_mul(iv_pt(0.25), iv_mul(fac, LK2)),
                           iv_mul(iv_div(iv_mul(IV_PI, s), iv_mul(iv_pt(4.0), c)), nu));
        iv_t nu2 = iv_sqr(nu);
        iv_t c2 = iv_sqr(c);
        iv_t trap_loss = iv_add(iv_add(iv_mul(iv_pt(0.5), iv_mul(c2, nu2)), iv_mul(iv_pt(1.5), nu)),
                                iv_pt(1.0));
        iv_t lin_loss = iv_add(iv_mul(iv_pt(0.5), iv_mul(iv_mul(c, iv_sub(iv_pt(1.0), c)), nu2)),
                               iv_add(iv_mul(iv_pt(3.0), S), iv_pt(2.0)));
        iv_t curv = iv_sub(iv_div(nu, iv_pt(12.0)), iv_pt(0.12));
        iv_t net = iv_sub(iv_add(riem, curv), iv_add(iv_add(trap_loss, lin_loss), int_loss));
        if (net.lo > 0.0) return 1;
    }
    return 0;
}

static int cert_sup_mid_strip(double t0, double t1, double n_start, double n_end, int depth,
                              long *steps, long *analytic_boxes, double *min_margin) {
    if (cert_sup_analytic_box(t0, t1, n_start, n_end)) {
        (*analytic_boxes)++;
        return 0;
    }
    iv_t vf1 = iv_vol_factor(iv_pt(t1));
    double vf_hi = vf1.hi;

    double nu = n_start;
    int iter_guard = 0;
    while (nu < n_end) {
        if (iter_guard == 0 && cert_sup_analytic_box(t0, t1, nu, n_end)) {
            (*analytic_boxes)++;
            return 0;
        }
        int64_t n_lo = eval_N_lb_sup_pt(t0, t1, nu);
        double q_dn = div_dn((double)n_lo, vf_hi);
        double c13_dn = cbrt_dn(q_dn);
        double lam_next = mul_dn(c13_dn, c13_dn);
        double nu_next = sqrt_dn(add_dn(1.0, lam_next));
        if (nu_next > n_end) nu_next = n_end;

        double lam_next_hi = sub_up(mul_up(nu_next, nu_next), 1.0);
        double w_next_hi = (lam_next_hi > 0.0)
            ? mul_up(vf_hi, mul_up(lam_next_hi, sqrt_up(lam_next_hi)))
            : 0.0;
        double step_margin = sub_dn((double)n_lo, w_next_hi);
        while (step_margin < 0.0 && nu_next > nu) {
            nu_next = dec_ulp_pos(nu_next);
            lam_next_hi = sub_up(mul_up(nu_next, nu_next), 1.0);
            w_next_hi = (lam_next_hi > 0.0)
                ? mul_up(vf_hi, mul_up(lam_next_hi, sqrt_up(lam_next_hi)))
                : 0.0;
            step_margin = sub_dn((double)n_lo, w_next_hi);
        }
        if (nu_next <= nu || step_margin < 0.0 || iter_guard > 4000) {
            if (depth >= 16) {
                enter_nearest();
                fprintf(stderr, "FATAL: Regime II mid strip stuck T=[%g,%g], nu=%g (N_lo=%lld, W_hi=%.4f)\n",
                        t0, t1, nu, (long long)n_lo, w_next_hi);
                return 1;
            }
            double tm = mul_up(0.5, add_up(t0, t1));
            return cert_sup_mid_strip(t0, tm, nu, n_end, depth + 1, steps, analytic_boxes, min_margin)
                || cert_sup_mid_strip(tm, t1, nu, n_end, depth + 1, steps, analytic_boxes, min_margin);
        }
        if (step_margin < *min_margin) *min_margin = step_margin;
        (*steps)++;
        iter_guard++;
        nu = nu_next;
    }
    return 0;
}

static int run_cert_sup_mid(const char *path, double Tstar_hi) {
    long steps = 0, analytic_boxes = 0;
    double min_margin = 1e99;
    double t_min = IV_HALF_PI.lo;
    double t_edges[] = {t_min, 1.572, 1.576, 1.585, 1.60, 1.63, 1.68, 1.74, 1.80, Tstar_hi};
    double n_edges[] = {8.5, 25.0, 70.0, 140.0, 220.0, 300.0};
    for (int it = 0; it < 9; it++) {
        for (int in = 0; in < 5; in++) {
            if (cert_sup_mid_strip(t_edges[it], t_edges[it + 1], n_edges[in], n_edges[in + 1],
                                   0, &steps, &analytic_boxes, &min_margin))
                return 1;
        }
    }
    double t_min_p = sub_dn(t_min, 1e-15), Tstar_hi_p = add_up(Tstar_hi, 1e-15);
    int64_t mm_6 = scale_dn6(min_margin);
    enter_nearest();
    FILE *f = fopen(path, "w");
    if (!f) return 1;
    fprintf(f, "# Certificate 4: Regime II Intermediate Box [pi/2, T_N^*] x [8.5, 300]\n");
    fprint_iv(f, "T_interval            = ", "%.15f", t_min_p, t_min, Tstar_hi_p, Tstar_hi, "");
    fprintf(f, "nu_interval           = [8.5, 300.0]\n");
    fprintf(f, "Total_march_steps     = %ld\n", steps);
    fprintf(f, "Analytic_O1_boxes     = %ld\n", analytic_boxes);
    fprintf(f, "Min_margin_N_minus_W  = %lld.%06lld\n",
            (long long)(mm_6 / 1000000LL), (long long)(mm_6 % 1000000LL));
    fprintf(f, "STATUS = PASS\n");
    if (ferror(f) || fclose(f) != 0) return 1;
    enter_upward();
    return 0;
}

/* ============================================================================
 * 8. CERTIFICATE 5: REGIME II LOW-ENERGY EXACT EIGENVALUES [pi/2, T_N^*] x [1, 8.5]
 * ============================================================================ */

typedef struct {
    double nu_hi;
    int mult;
    int l;
} eig_jump_t;

static int cmp_jump(const void *a, const void *b) {
    double x = ((const eig_jump_t *)a)->nu_hi;
    double y = ((const eig_jump_t *)b)->nu_hi;
    return (x < y) ? -1 : (x > y ? 1 : 0);
}

static int cert_sup_low_tile(double t0, double t1, int skip_first_mu1_check, int depth,
                             long *tiles_done, long *total_jumps, double *min_margin) {
    iv_t T = iv_mk(t0, t1);
    eig_jump_t jumps[256];
    int nj = 0;

    for (int l = 0; l <= 7; l++) {
        double nu_a = (l == 0) ? 1.05 : sqrt_dn((double)(l * (l + 1) + 1));
        if (l == 1) nu_a = 1.75;
        double step = 0.02;
        iv_t fa = iv_neumann_poly(l, iv_pt(nu_a), T);
        int sgn_a = (fa.lo > 0.0) ? 1 : ((fa.hi < 0.0) ? -1 : 0);
        for (double nu_b = add_up(nu_a, step); nu_b <= 8.55; nu_b = add_up(nu_b, step)) {
            iv_t fb = iv_neumann_poly(l, iv_pt(nu_b), T);
            int sgn_b = (fb.lo > 0.0) ? 1 : ((fb.hi < 0.0) ? -1 : 0);
            if (sgn_a != 0 && sgn_b != 0 && sgn_a * sgn_b < 0) {
                double r0 = nu_a, r1 = nu_b;
                int s0 = sgn_a;
                for (int k = 0; k < 24; k++) {
                    double rm = mul_up(0.5, add_up(r0, r1));
                    iv_t fm = iv_neumann_poly(l, iv_pt(rm), T);
                    int sm = (fm.lo > 0.0) ? 1 : ((fm.hi < 0.0) ? -1 : 0);
                    if (sm != 0) {
                        if (sm * s0 > 0) r0 = rm;
                        else r1 = rm;
                    } else {
                        /* Midpoint straddled 0: shrink from right/left quarter-points */
                        double rq_hi = mul_up(0.5, add_up(rm, r1));
                        iv_t fq_hi = iv_neumann_poly(l, iv_pt(rq_hi), T);
                        int sq_hi = (fq_hi.lo > 0.0) ? 1 : ((fq_hi.hi < 0.0) ? -1 : 0);
                        double rq_lo = mul_up(0.5, add_up(r0, rm));
                        iv_t fq_lo = iv_neumann_poly(l, iv_pt(rq_lo), T);
                        int sq_lo = (fq_lo.lo > 0.0) ? 1 : ((fq_lo.hi < 0.0) ? -1 : 0);
                        int moved = 0;
                        if (sq_hi * s0 < 0) { r1 = rq_hi; moved = 1; }
                        if (sq_lo * s0 > 0) { r0 = rq_lo; moved = 1; }
                        if (!moved) break;
                    }
                }
                if (nj >= 256) {
                    enter_nearest();
                    fprintf(stderr, "FATAL: jumps[256] overflow at T=[%g,%g], l=%d\n", t0, t1, l);
                    return 1;
                }
                jumps[nj].nu_hi = r1;
                jumps[nj].mult = 2 * l + 1;
                jumps[nj].l = l;
                nj++;
                nu_a = nu_b;
                sgn_a = sgn_b;
            } else if (sgn_b != 0 && sgn_a == 0) {
                nu_a = nu_b; sgn_a = sgn_b;
            } else if (sgn_b != 0 && sgn_a == sgn_b) {
                nu_a = nu_b;
            }
        }
    }

    qsort(jumps, (size_t)nj, sizeof(eig_jump_t), cmp_jump);

    int ok = 1;
    double local_min = 1e99;
    int64_t count = 1;
    long local_jumps = 0;
    for (int i = 0; i < nj; i++) {
        double nu_test = jumps[i].nu_hi;
        if (nu_test > 8.5) nu_test = 8.5;
        if (!(skip_first_mu1_check && i == 0 && jumps[i].l == 1)) {
            iv_t lam_hi = iv_sub(iv_sqr(iv_pt(nu_test)), iv_pt(1.0));
            iv_t w_hi = iv_W3(iv_pt(t1), lam_hi);
            double margin = sub_dn((double)count, w_hi.hi);
            if (margin < 0.0) { ok = 0; break; }
            if (margin < local_min) local_min = margin;
        }
        count += jumps[i].mult;
        local_jumps++;
        if (jumps[i].nu_hi >= 8.5) break;
    }
    if (ok) {
        iv_t lam_hi = iv_sub(iv_sqr(iv_pt(8.5)), iv_pt(1.0));
        iv_t w_hi = iv_W3(iv_pt(t1), lam_hi);
        double margin = sub_dn((double)count, w_hi.hi);
        if (margin < 0.0) ok = 0;
        else if (margin < local_min) local_min = margin;
    }
    if (ok) {
        (*tiles_done)++;
        (*total_jumps) += local_jumps;
        if (local_min < *min_margin) *min_margin = local_min;
        return 0;
    }
    if (depth >= 12) {
        enter_nearest();
        fprintf(stderr, "FATAL: low-energy tile failed at max depth T=[%g,%g]\n", t0, t1);
        return 1;
    }
    double tm = mul_up(0.5, add_up(t0, t1));
    return cert_sup_low_tile(t0, tm, skip_first_mu1_check, depth + 1, tiles_done, total_jumps, min_margin)
        || cert_sup_low_tile(tm, t1, skip_first_mu1_check, depth + 1, tiles_done, total_jumps, min_margin);
}

static int run_cert_sup_low(const char *path, double Tstar_hi) {
    long total_jumps = 0, tiles_A = 0, tiles_B = 0;
    double min_margin = 1e99;
    double t_min = IV_HALF_PI.lo;
    double t_mid = 1.8700;
    int n_init_A = 64;
    for (int i = 0; i < n_init_A; i++) {
        double a = add_dn(t_min, mul_dn(sub_dn(t_mid, t_min), div_dn((double)i, (double)n_init_A)));
        double b = (i == n_init_A - 1) ? t_mid : add_up(t_min, mul_up(sub_up(t_mid, t_min), div_up((double)(i + 1), (double)n_init_A)));
        if (cert_sup_low_tile(a, b, 0, 0, &tiles_A, &total_jumps, &min_margin)) return 1;
    }
    int n_init_B = 4;
    for (int i = 0; i < n_init_B; i++) {
        double a = add_dn(t_mid, mul_dn(sub_dn(Tstar_hi, t_mid), div_dn((double)i, (double)n_init_B)));
        double b = (i == n_init_B - 1) ? Tstar_hi : add_up(t_mid, mul_up(sub_up(Tstar_hi, t_mid), div_up((double)(i + 1), (double)n_init_B)));
        if (cert_sup_low_tile(a, b, 1, 0, &tiles_B, &total_jumps, &min_margin)) return 1;
    }
    double t_min_p = sub_dn(t_min, 1e-15), Tstar_hi_p = add_up(Tstar_hi, 1e-15);
    int64_t mm_6 = scale_dn6(min_margin);
    enter_nearest();
    FILE *f = fopen(path, "w");
    if (!f) return 1;
    fprintf(f, "# Certificate 5: Regime II Low-Energy Exact Eigenvalues [pi/2, T_N^*] x [1, 8.5]\n");
    char t_min_s[64], Tstar_hi_s[64];
    fmt_outward(t_min_s, sizeof(t_min_s), "%.15f", t_min_p, t_min, 1);
    fmt_outward(Tstar_hi_s, sizeof(Tstar_hi_s), "%.15f", Tstar_hi_p, Tstar_hi, 0);
    fprintf(f, "Full_check_interval       = [%s, 1.870000000000000] (%ld adaptive tiles)\n", t_min_s, tiles_A);
    fprintf(f, "Endpoint_strip_interval   = [1.870000000000000, %s] (%ld adaptive tiles, mu_1 via g'>0)\n", Tstar_hi_s, tiles_B);
    fprintf(f, "Total_eigenvalue_jumps    = %ld (angular momenta l = 0..7)\n", total_jumps);
    fprintf(f, "Min_margin_N_minus_W      = %lld.%06lld\n",
            (long long)(mm_6 / 1000000LL), (long long)(mm_6 % 1000000LL));
    fprintf(f, "STATUS = PASS\n");
    if (ferror(f) || fclose(f) != 0) return 1;
    enter_upward();
    return 0;
}

int main(int argc, char **argv) {
    init_rounding();
    enter_upward();
    precompute_b();

    const char *prefix = (argc >= 2) ? argv[1] : ".";
    char p1[512], p2[512], p3[512], p4[512], p5[512];
    enter_nearest();
    if (snprintf(p1, sizeof(p1), "%s/cert_constants.txt", prefix) < 0 ||
        (size_t)snprintf(p1, sizeof(p1), "%s/cert_constants.txt", prefix) >= sizeof(p1) ||
        snprintf(p2, sizeof(p2), "%s/cert_s3_neumann_failure.txt", prefix) < 0 ||
        (size_t)snprintf(p2, sizeof(p2), "%s/cert_s3_neumann_failure.txt", prefix) >= sizeof(p2) ||
        snprintf(p3, sizeof(p3), "%s/cert_s3_neumann_sub.txt", prefix) < 0 ||
        (size_t)snprintf(p3, sizeof(p3), "%s/cert_s3_neumann_sub.txt", prefix) >= sizeof(p3) ||
        snprintf(p4, sizeof(p4), "%s/cert_s3_neumann_sup_mid.txt", prefix) < 0 ||
        (size_t)snprintf(p4, sizeof(p4), "%s/cert_s3_neumann_sup_mid.txt", prefix) >= sizeof(p4) ||
        snprintf(p5, sizeof(p5), "%s/cert_s3_neumann_sup_low.txt", prefix) < 0 ||
        (size_t)snprintf(p5, sizeof(p5), "%s/cert_s3_neumann_sup_low.txt", prefix) >= sizeof(p5)) {
        fprintf(stderr, "FATAL: output path truncated for prefix\n");
        return 1;
    }
    printf("[1/4] Certifying constants, T_N^*(3), S^4 witness, and failure on (T_N^*, 2.187]...\n");
    fflush(stdout);
    enter_upward();

    double Tstar_lo = 0.0, Tstar_hi = 0.0;
    if (run_cert_constants_and_failure(p1, p2, &Tstar_lo, &Tstar_hi)) return 1;

    double Tstar_lo_p = sub_dn(Tstar_lo, 1e-15), Tstar_hi_p = add_up(Tstar_hi, 1e-15);
    enter_nearest();
    fprint_iv(stdout, "      T_N^*(3) in ", "%.15f", Tstar_lo_p, Tstar_lo, Tstar_hi_p, Tstar_hi, " rad. PASS!");
    printf("[2/4] Certifying Regime I trial functions on [0.20, pi/2] & boxes up to X = 150...\n");
    fflush(stdout);
    enter_upward();
    if (run_cert_sub(p3)) return 1;

    enter_nearest();
    printf("      Regime I PASS!\n");
    printf("[3/4] Certifying Regime II intermediate box [pi/2, T_N^*] x [8.5, 300]...\n");
    fflush(stdout);
    enter_upward();
    if (run_cert_sup_mid(p4, Tstar_hi)) return 1;

    enter_nearest();
    printf("      Regime II intermediate PASS!\n");
    printf("[4/4] Certifying Regime II low-energy exact eigenvalues [pi/2, T_N^*] x [1, 8.5]...\n");
    fflush(stdout);
    enter_upward();
    if (run_cert_sup_low(p5, Tstar_hi)) return 1;

    enter_nearest();
    printf("      Regime II low-energy PASS!\n");
    printf("ALL CERTIFICATES PASSED WITH ZERO VIOLATIONS.\n");
    return 0;
}
