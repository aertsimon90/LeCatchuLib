/*
 * Fast fixed-width fold for common sizes (intr bit-length up to ~85).
 * Uses true modulus (no 2^k truncation). Precomputed reciprocal for %.
 */
#ifndef LC_FAST_H
#define LC_FAST_H

#include "_bignum.h"

#if defined(_MSC_VER)
#define LC_INLINE static __forceinline
#elif defined(__GNUC__)
#define LC_INLINE static inline __attribute__((always_inline))
#else
#define LC_INLINE static inline
#endif

typedef struct { uint64_t lo, hi; } u2;
typedef struct { uint64_t w[4]; } u4;

typedef struct {
    u2 p, m;
    uint64_t d1, d0, v;   /* normalised divisor and its reciprocal */
    unsigned s;           /* normalisation shift */
    unsigned sh;          /* bit_length(m) / 2 */
    unsigned hbits, sbits; /* operand limits that keep products in range */
    uint16_t tab4[10000]; /* S-box applied to four digits at once */
} lc_fast;

LC_INLINE u2 u2_make(uint64_t lo, uint64_t hi) { u2 r; r.lo = lo; r.hi = hi; return r; }
LC_INLINE u2 u2_add1(u2 a, uint64_t v) { a.lo += v; a.hi += a.lo < v; return a; }
LC_INLINE u2 u2_add(u2 a, u2 b)
{
    u2 r;
    r.lo = a.lo + b.lo;
    r.hi = a.hi + b.hi + (r.lo < a.lo);
    return r;
}
LC_INLINE u2 u2_sub(u2 a, u2 b)
{
    return u2_make(a.lo - b.lo, a.hi - b.hi - (a.lo < b.lo));
}
LC_INLINE u2 u2_xor(u2 a, u2 b) { return u2_make(a.lo ^ b.lo, a.hi ^ b.hi); }
LC_INLINE u2 u2_shr(u2 a, unsigned n) /* n < 64 */
{
    if (!n)
        return a;
    return u2_make((a.lo >> n) | (a.hi << (64 - n)), a.hi >> n);
}
LC_INLINE int u2_fits(u2 a, unsigned bits) /* a < 2^bits */
{
    if (bits >= 128)
        return 1;
    if (bits >= 64)
        return (a.hi >> (bits - 64)) == 0;
    return a.hi == 0 && (a.lo >> bits) == 0;
}

LC_INLINE u4 u2_mul(u2 a, u2 b)
{
    u4 r;
    uint64_t c;
    r.w[0] = lc_mul64(a.lo, b.lo, &c);
    r.w[1] = lc_muladd(a.hi, b.lo, c, 0, &r.w[2]);
    r.w[1] = lc_muladd(a.lo, b.hi, r.w[1], 0, &c);
    r.w[2] = lc_muladd(a.hi, b.hi, r.w[2], c, &r.w[3]);
    return r;
}

/* remainder of (r:n0) divided by (d1:d0), given r < (d1:d0) */
LC_INLINE u2 lc_step(const lc_fast *f, u2 r, uint64_t n0)
{
    u2 q, d = u2_make(f->d0, f->d1), t;
    uint64_t r1, mask;
    q.lo = lc_mul64(r.hi, f->v, &q.hi);
    q = u2_add(q, r);
    r1 = r.lo - q.hi * f->d1;
    r = u2_sub(u2_make(n0, r1), d);
    t.lo = lc_mul64(f->d0, q.hi, &t.hi);
    r = u2_sub(r, t);
    mask = 0 - (uint64_t)(r.hi >= q.lo);
    r = u2_add(r, u2_make(d.lo & mask, d.hi & mask));
    if (r.hi > d.hi || (r.hi == d.hi && r.lo >= d.lo))
        r = u2_sub(r, d);
    return r;
}

/* x % m, for x << s < 2^256 */
LC_INLINE u2 lc_fast_mod(const lc_fast *f, u4 x)
{
    unsigned s = f->s, b = s & 63;
    uint64_t y[4];
    u2 r;
    if (s >= 64) {
        x.w[3] = x.w[2];
        x.w[2] = x.w[1];
        x.w[1] = x.w[0];
        x.w[0] = 0;
    }
    if (b) {
        y[3] = (x.w[3] << b) | (x.w[2] >> (64 - b));
        y[2] = (x.w[2] << b) | (x.w[1] >> (64 - b));
        y[1] = (x.w[1] << b) | (x.w[0] >> (64 - b));
        y[0] = x.w[0] << b;
    } else {
        memcpy(y, x.w, sizeof(y));
    }
    r = u2_make(y[3], 0);
    r = lc_step(f, r, y[2]);
    r = lc_step(f, r, y[1]);
    r = lc_step(f, r, y[0]);
    if (s >= 64) /* remainder >> s */
        return u2_make(r.hi >> b, 0);
    return u2_shr(r, b);
}

/* a = a / 10^8, returns a % 10^8; a < 2^96 */
LC_INLINE uint32_t lc_div1e8(u2 *a)
{
    const uint32_t d = 100000000u;
    uint64_t n, q1, q0;
    n = a->hi;
    a->hi = n / d;
    n = ((n % d) << 32) | (a->lo >> 32);
    q1 = n / d;
    n = ((n % d) << 32) | (uint32_t)a->lo;
    q0 = n / d;
    a->lo = (q1 << 32) | q0;
    return (uint32_t)(n % d);
}

/* S-box over the significant digits of v (v == 0 is the single digit "0") */
LC_INLINE uint64_t lc_sub_lead(const uint8_t *dig, uint64_t v)
{
    uint64_t out = 0, scale = 1;
    do {
        out += dig[v % 10] * scale;
        v /= 10;
        scale *= 10;
    } while (v);
    return out;
}

LC_INLINE uint64_t lc_sub8(const lc_fast *f, uint32_t v)
{
    return (uint64_t)f->tab4[v / 10000] * 10000u + f->tab4[v % 10000];
}

/* int(str(a).translate(sbox)), a < 2^85 */
LC_INLINE u2 lc_fast_translate(const lc_fast *f, const uint8_t *dig, u2 a)
{
    uint32_t low, mid;
    u2 r;
    if (a.hi == 0 && a.lo < 100000000u)
        return u2_make(lc_sub_lead(dig, a.lo), 0);
    low = lc_div1e8(&a);
    if (a.hi == 0 && a.lo < 100000000u)
        return u2_make(lc_sub_lead(dig, a.lo) * 100000000u + lc_sub8(f, low), 0);
    mid = lc_div1e8(&a);
    r.lo = lc_mul64(lc_sub_lead(dig, a.lo), 10000000000000000ULL, &r.hi);
    return u2_add1(r, lc_sub8(f, mid) * 100000000u + lc_sub8(f, low));
}

/* ((h+1)*(p+s) ^ ((h+1)*(p+s) >> 1) ^ s) % m */
LC_INLINE u2 lc_fast_core(const lc_fast *f, u2 h, u2 s)
{
    u4 out = u2_mul(u2_add1(h, 1), u2_add(f->p, s));
    int i;
    for (i = 0; i < 3; i++)
        out.w[i] ^= (out.w[i] >> 1) | (out.w[i + 1] << 63);
    out.w[3] ^= out.w[3] >> 1;
    out.w[0] ^= s.lo;
    out.w[1] ^= s.hi;
    return lc_fast_mod(f, out);
}

/* a >> n for n < 128 */
LC_INLINE u2 lc_shr_any(u2 a, unsigned n)
{
    return n >= 64 ? u2_make(a.hi >> (n - 64), 0) : u2_shr(a, n);
}

LC_INLINE u2 lc_fast_fold(const lc_fast *f, const uint8_t *dig, int max_mode,
                          u2 h, u2 salt)
{
    u2 s = u2_add1(salt, 1), s2, hh, x;
    u4 y;
    hh = lc_fast_core(f, h, s);
    hh = u2_xor(hh, lc_shr_any(hh, f->sh));
    s2 = u2_xor(s, hh);
    x = lc_fast_translate(f, dig, hh);
    y = u2_mul(s2, f->p);
    y.w[0] ^= x.lo;
    y.w[1] ^= x.hi;
    x = lc_fast_mod(f, y);
    if (max_mode)
        x = lc_fast_core(f, x, u2_add1(s2, 1));
    x = u2_xor(x, lc_shr_any(x, f->sh));
    /* x < 2^bit_length(m) <= 2m, so one subtraction is the whole "% m" */
    if (x.hi > f->m.hi || (x.hi == f->m.hi && x.lo >= f->m.lo))
        x = u2_sub(x, f->m);
    return x;
}

/* m must satisfy 2^3 <= m < 2^84 and p < m */
static void lc_fast_init(lc_fast *f, u2 p, u2 m, const uint8_t *dig)
{
    unsigned bits = 0, i;
    u2 t = m, d, rem = {0, 0};
    uint64_t q = 0;

    while (t.lo || t.hi) {
        t = u2_make((t.lo >> 1) | (t.hi << 63), t.hi >> 1);
        bits++;
    }
    f->p = p;
    f->m = m;
    f->s = 128 - bits;
    f->sh = bits >> 1;
    f->hbits = bits > 9 ? bits : 9;
    f->sbits = bits + 42;
    d = m;
    for (i = 0; i < f->s; i++)
        d = u2_add(d, d);
    f->d1 = d.hi;
    f->d0 = d.lo;

    /* v = floor((2^192 - 1) / d) - 2^64 by long division */
    for (i = 0; i < 192; i++) {
        uint64_t carry = rem.hi >> 63;
        rem = u2_add1(u2_add(rem, rem), 1);
        q <<= 1;
        if (carry || rem.hi > d.hi || (rem.hi == d.hi && rem.lo >= d.lo)) {
            rem = u2_sub(rem, d);
            q |= 1;
        }
    }
    f->v = q;

    for (i = 0; i < 10000; i++)
        f->tab4[i] = (uint16_t)(dig[i / 1000] * 1000 + dig[i / 100 % 10] * 100 +
                                dig[i / 10 % 10] * 10 + dig[i % 10]);
}

#endif
