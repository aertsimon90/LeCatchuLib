/*
 * Fixed-width modular arithmetic helpers (u512 / u2048 style).
 * All reductions are true modulus operations (no power-of-two wrap/truncation).
 * Numbers are little-endian arrays of uint64_t. Compiler intrinsics are used
 * for the 64x64->128 multiply when present, with a portable fallback.
 * Plain C99, no external library.
 */
#ifndef LC_BIGNUM_H
#define LC_BIGNUM_H

#include <stdint.h>
#include <string.h>

#if !defined(LC_PORTABLE_MUL) && defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
#include <intrin.h>
#endif

#define LC_MOD_LIMBS 64 /* largest Diffie-Hellman modulus: 4096 bits */

static inline uint64_t lc_mul64(uint64_t a, uint64_t b, uint64_t *hi)
{
#if !defined(LC_PORTABLE_MUL) && defined(__SIZEOF_INT128__)
    unsigned __int128 r = (unsigned __int128)a * b;
    *hi = (uint64_t)(r >> 64);
    return (uint64_t)r;
#elif !defined(LC_PORTABLE_MUL) && defined(_MSC_VER) && defined(_M_X64)
    return _umul128(a, b, hi);
#elif !defined(LC_PORTABLE_MUL) && defined(_MSC_VER) && defined(_M_ARM64)
    *hi = __umulh(a, b);
    return a * b;
#else
    uint64_t al = (uint32_t)a, ah = a >> 32, bl = (uint32_t)b, bh = b >> 32;
    uint64_t ll = al * bl, lh = al * bh, hl = ah * bl, hh = ah * bh;
    uint64_t mid = (ll >> 32) + (uint32_t)lh + (uint32_t)hl;
    *hi = hh + (lh >> 32) + (hl >> 32) + (mid >> 32);
    return (mid << 32) | (uint32_t)ll;
#endif
}

/* a*b + c + d never overflows 128 bits */
static inline uint64_t lc_muladd(uint64_t a, uint64_t b, uint64_t c, uint64_t d,
                                 uint64_t *hi)
{
    uint64_t h, lo = lc_mul64(a, b, &h);
    lo += c;
    h += lo < c;
    lo += d;
    h += lo < d;
    *hi = h;
    return lo;
}

/* r = a + b, an >= bn; returns the carry. r may alias a or b. */
static uint64_t lc_add(uint64_t *r, const uint64_t *a, int an,
                       const uint64_t *b, int bn)
{
    uint64_t carry = 0;
    int i;
    for (i = 0; i < an; i++) {
        uint64_t x = a[i], y = i < bn ? b[i] : 0;
        uint64_t s = x + y, c = s < x;
        s += carry;
        c |= s < carry;
        r[i] = s;
        carry = c;
    }
    return carry;
}

/* r[an+bn] = a * b; r must not alias the inputs */
static void lc_mul(uint64_t *r, const uint64_t *a, int an,
                   const uint64_t *b, int bn)
{
    int i, j;
    memset(r, 0, (size_t)(an + bn) * sizeof(*r));
    for (i = 0; i < bn; i++) {
        uint64_t carry = 0;
        for (j = 0; j < an; j++)
            r[i + j] = lc_muladd(a[j], b[i], r[i + j], carry, &carry);
        r[i + an] = carry;
    }
}

/* a = a * m + add; returns the new top limb */
static uint64_t lc_mul_add_1(uint64_t *a, int n, uint64_t m, uint64_t add)
{
    int i;
    for (i = 0; i < n; i++)
        a[i] = lc_muladd(a[i], m, add, 0, &add);
    return add;
}

/* a = a / d in place, returns a % d */
static uint32_t lc_divrem_u32(uint64_t *a, int n, uint32_t d)
{
    uint64_t rem = 0;
    int i;
    for (i = n - 1; i >= 0; i--) {
        uint64_t hi = (rem << 32) | (a[i] >> 32);
        uint64_t qh = hi / d, lo, ql;
        rem = hi - qh * d;
        lo = (rem << 32) | (uint32_t)a[i];
        ql = lo / d;
        rem = lo - ql * d;
        a[i] = (qh << 32) | ql;
    }
    return (uint32_t)rem;
}

static int lc_bits32(uint32_t x)
{
    int n = 0;
    while (x) {
        x >>= 1;
        n++;
    }
    return n;
}

/*
 * r[mn] = a % m (Knuth, TAOCP vol. 2, algorithm D, base 2^32).
 * Requires an >= mn, m[mn-1] != 0, an <= 16, mn <= 16. r may alias a.
 */
static void lc_mod(uint64_t *r, const uint64_t *a, int an,
                   const uint64_t *m, int mn)
{
    uint32_t u[33], v[32];
    int un = 2 * an, vn = 2 * mn, i, j, s;

    for (i = 0; i < an; i++) {
        u[2 * i] = (uint32_t)a[i];
        u[2 * i + 1] = (uint32_t)(a[i] >> 32);
    }
    for (i = 0; i < mn; i++) {
        v[2 * i] = (uint32_t)m[i];
        v[2 * i + 1] = (uint32_t)(m[i] >> 32);
    }
    if (v[vn - 1] == 0)
        vn--;

    if (vn == 1) {
        uint64_t rem = 0;
        for (i = un - 1; i >= 0; i--)
            rem = ((rem << 32) | u[i]) % v[0];
        memset(r, 0, (size_t)mn * sizeof(*r));
        r[0] = rem;
        return;
    }

    /* normalise so that the top divisor digit has its high bit set */
    s = 32 - lc_bits32(v[vn - 1]);
    if (s) {
        for (i = vn - 1; i > 0; i--)
            v[i] = (v[i] << s) | (v[i - 1] >> (32 - s));
        v[0] <<= s;
        u[un] = u[un - 1] >> (32 - s);
        for (i = un - 1; i > 0; i--)
            u[i] = (u[i] << s) | (u[i - 1] >> (32 - s));
        u[0] <<= s;
    } else {
        u[un] = 0;
    }

    for (j = un - vn; j >= 0; j--) {
        uint64_t top = ((uint64_t)u[j + vn] << 32) | u[j + vn - 1];
        uint64_t q = top / v[vn - 1], rh = top % v[vn - 1];
        uint64_t carry = 0, t;
        uint32_t borrow = 0;

        while ((q >> 32) || q * v[vn - 2] > ((rh << 32) | u[j + vn - 2])) {
            q--;
            rh += v[vn - 1];
            if (rh >> 32)
                break;
        }
        for (i = 0; i < vn; i++) {
            uint64_t p = q * v[i] + carry;
            carry = p >> 32;
            t = (uint64_t)u[i + j] - (uint32_t)p - borrow;
            u[i + j] = (uint32_t)t;
            borrow = (uint32_t)(t >> 63);
        }
        t = (uint64_t)u[j + vn] - carry - borrow;
        u[j + vn] = (uint32_t)t;
        if (t >> 63) { /* q was one too large: add the divisor back */
            uint64_t c = 0;
            for (i = 0; i < vn; i++) {
                c += (uint64_t)u[i + j] + v[i];
                u[i + j] = (uint32_t)c;
                c >>= 32;
            }
            u[j + vn] += (uint32_t)c;
        }
    }

    memset(r, 0, (size_t)mn * sizeof(*r));
    for (i = 0; i < vn; i++) {
        uint32_t d = u[i] >> s;
        if (s && i + 1 < vn)
            d |= u[i + 1] << (32 - s);
        r[i / 2] |= (uint64_t)d << (32 * (i % 2));
    }
}

/* ------------------------------------------- Montgomery exponentiation */

/* a = (a - m) if (top:a) >= m */
static void lc_reduce_once(uint64_t *a, uint64_t top, const uint64_t *m, int n)
{
    uint64_t t[LC_MOD_LIMBS], borrow = 0;
    int i;
    for (i = 0; i < n; i++) {
        uint64_t d = a[i] - m[i], b = a[i] < m[i];
        b |= d < borrow;
        t[i] = d - borrow;
        borrow = b;
    }
    if (top || !borrow)
        memcpy(a, t, (size_t)n * sizeof(*a));
}

#if defined(_MSC_VER)
#define LC_FORCE static __forceinline
#elif defined(__GNUC__)
#define LC_FORCE static inline __attribute__((always_inline))
#else
#define LC_FORCE static inline
#endif

/* r = a * b / 2^(64n) mod m, for a, b < m. r may alias a or b. */
LC_FORCE void lc_montmul_n(uint64_t *r, const uint64_t *a, const uint64_t *b,
                       const uint64_t *m, uint64_t m0inv, int n)
{
    uint64_t t[LC_MOD_LIMBS + 2];
    int i, j;

    if (n < 1 || n > LC_MOD_LIMBS)
        return;
    memset(t, 0, (size_t)(n + 2) * sizeof(*t));
    for (i = 0; i < n; i++) {
        uint64_t carry = 0, q;
        for (j = 0; j < n; j++)
            t[j] = lc_muladd(a[j], b[i], t[j], carry, &carry);
        t[n] += carry;
        t[n + 1] = t[n] < carry;

        q = t[0] * m0inv;
        (void)lc_muladd(q, m[0], t[0], 0, &carry);
        for (j = 1; j < n; j++)
            t[j - 1] = lc_muladd(q, m[j], t[j], carry, &carry);
        t[n - 1] = t[n] + carry;
        t[n] = t[n + 1] + (t[n - 1] < carry);
    }
    lc_reduce_once(t, t[n], m, n);
    memcpy(r, t, (size_t)n * sizeof(*r));
}

/* the constant size lets the compiler unroll the 2048 bit case */
static void lc_montmul(uint64_t *r, const uint64_t *a, const uint64_t *b,
                       const uint64_t *m, uint64_t m0inv, int n)
{
    if (n == 32)
        lc_montmul_n(r, a, b, m, m0inv, 32);
    else
        lc_montmul_n(r, a, b, m, m0inv, n);
}

/* rr = 2^(128n) mod m */
static void lc_rr(uint64_t *rr, const uint64_t *m, int n)
{
    int i;
    memset(rr, 0, (size_t)n * sizeof(*rr));
    rr[0] = 1;
    lc_reduce_once(rr, 0, m, n);
    for (i = 0; i < 128 * n; i++) {
        uint64_t top = lc_add(rr, rr, n, rr, n);
        lc_reduce_once(rr, top, m, n);
    }
}

/* Jacobi symbol (a/b), b odd, a < b; binary algorithm, destroys a and b */
static int lc_jacobi(uint64_t *a, uint64_t *b, int n)
{
    uint64_t *x = a, *y = b, *tmp;
    int sign = 1, i;

    for (;;) {
        int limb = 0, bit = 0;
        while (limb < n && !x[limb])
            limb++;
        if (limb == n)
            break; /* x == 0 */
        while (!((x[limb] >> bit) & 1))
            bit++;
        if (limb || bit) { /* strip factors of two */
            for (i = 0; i + limb < n; i++) {
                uint64_t v = x[i + limb] >> bit;
                if (bit && i + limb + 1 < n)
                    v |= x[i + limb + 1] << (64 - bit);
                x[i] = v;
            }
            for (; i < n; i++)
                x[i] = 0;
            if ((bit & 1) && ((y[0] & 7) == 3 || (y[0] & 7) == 5))
                sign = -sign;
        }
        for (i = n - 1; i > 0 && x[i] == y[i]; i--)
            ;
        if (x[i] < y[i]) {
            tmp = x;
            x = y;
            y = tmp;
            if ((x[0] & 3) == 3 && (y[0] & 3) == 3)
                sign = -sign;
        }
        { /* x -= y */
            uint64_t borrow = 0;
            for (i = 0; i < n; i++) {
                uint64_t d = x[i] - y[i], c = x[i] < y[i];
                c |= d < borrow;
                x[i] = d - borrow;
                borrow = c;
            }
        }
        while (n > 1 && !x[n - 1] && !y[n - 1])
            n--;
    }
    for (i = 1; i < n; i++)
        if (y[i])
            return 0;
    return y[0] == 1 ? sign : 0;
}

/* r = base^exp mod m. m odd, base < m, all n limbs except exp (en limbs). */
static void lc_powm(uint64_t *r, const uint64_t *base, const uint64_t *exp,
                    int en, const uint64_t *m, int n)
{
    uint64_t table[16][LC_MOD_LIMBS], acc[LC_MOD_LIMBS];
    uint64_t rr[LC_MOD_LIMBS], one[LC_MOD_LIMBS];
    uint64_t inv = m[0]; /* Newton iteration for m[0]^-1 mod 2^64 */
    size_t bytes = (size_t)n * sizeof(uint64_t);
    int i, k;

    if (n < 1 || n > LC_MOD_LIMBS)
        return;
    for (i = 0; i < 6; i++)
        inv *= 2 - m[0] * inv;
    inv = 0 - inv;

    memset(one, 0, bytes);
    one[0] = 1;
    lc_rr(rr, m, n);

    lc_montmul(table[0], one, rr, m, inv, n);
    lc_montmul(table[1], base, rr, m, inv, n);
    for (i = 2; i < 16; i++)
        lc_montmul(table[i], table[i - 1], table[1], m, inv, n);

    memcpy(acc, table[0], bytes);
    for (i = en * 16 - 1; i >= 0; i--) { /* fixed 4 bit window */
        for (k = 0; k < 4; k++)
            lc_montmul(acc, acc, acc, m, inv, n);
        lc_montmul(acc, acc, table[(exp[i / 16] >> (4 * (i % 16))) & 15], m, inv, n);
    }
    lc_montmul(r, acc, one, m, inv, n);
}

#endif
