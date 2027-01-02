/*
 * LeCatchu v10 (LehnCATH5) - C core.
 *
 * Bit-for-bit port of the hot loops in _pure.py. All big integer arithmetic is
 * done by _bignum.h on fixed stack buffers (plain C, no external library).
 * Inputs are validated by the Python wrapper, which falls back to the original
 * Python code for anything outside the limits below.
 *
 * Limits: p < 2^512, 1 < intr < 2^512, 1 <= chunk_size <= 63.  Full modulus-preserving arithmetic (no 2^k wrap/truncation).
 * With those limits every intermediate stays far below NUM_BITS.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include "_bignum.h"
#include "_fast.h"

#define NUM_BITS 1024
#define NL (NUM_BITS / 64)
#define LIMB_BYTES 8
#define INT_BYTES 64 /* u512: size of p, intr and key-stream words (modulus-preserving) */
#define DEC_DIGITS 9
#define DEC_BASE 1000000000u

#if defined(_WIN32) || (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
#define HOST_LITTLE_ENDIAN 1
#else
#define HOST_LITTLE_ENDIAN 0
#endif

/* Unsigned integer; n is the number of significant limbs (0 means zero). */
typedef struct {
    uint64_t d[NL];
    int n;
} num;

typedef struct {
    num p, m;
    unsigned sh;            /* intr.bit_length() >> 1 */
    int max_mode;
    int chunk;
    uint8_t dig[10];        /* S-box */
    uint8_t pair[100];      /* S-box applied to two digits at once */
    int has_fast;
    lc_fast fast;
} ctx;

/* ---------------------------------------------------------------- numbers */

static void norm(num *a)
{
    while (a->n > 0 && a->d[a->n - 1] == 0)
        a->n--;
}

static void from_le(num *a, const uint8_t *s, Py_ssize_t len)
{
    a->n = (int)((len + LIMB_BYTES - 1) / LIMB_BYTES);
    if (a->n == 0)
        return;
    a->d[a->n - 1] = 0;
#if HOST_LITTLE_ENDIAN
    memcpy(a->d, s, (size_t)len);
#else
    {
        Py_ssize_t i;
        memset(a->d, 0, (size_t)a->n * sizeof(uint64_t));
        for (i = 0; i < len; i++)
            a->d[i / LIMB_BYTES] |= (uint64_t)s[i] << (8 * (i % LIMB_BYTES));
    }
#endif
    norm(a);
}

/* big endian, with the 0x01 chunk prefix */
static void from_chunk(num *a, const uint8_t *s, Py_ssize_t len)
{
    uint8_t le[INT_BYTES];
    Py_ssize_t i;
    for (i = 0; i < len; i++)
        le[i] = s[len - 1 - i];
    le[len] = 1;
    from_le(a, le, len + 1);
}

static uint8_t byte_at(const num *a, Py_ssize_t i)
{
    if (i / LIMB_BYTES >= a->n)
        return 0;
    return (uint8_t)(a->d[i / LIMB_BYTES] >> (8 * (i % LIMB_BYTES)));
}

static size_t bit_length(const num *a)
{
    uint64_t top;
    size_t bits;
    if (!a->n)
        return 0;
    bits = 64 * (size_t)(a->n - 1);
    for (top = a->d[a->n - 1]; top; top >>= 1)
        bits++;
    return bits;
}

static void add_u64(num *r, const num *a, uint64_t v)
{
    int i, n = a->n;
    for (i = 0; i < n || v; i++) {
        uint64_t x = i < n ? a->d[i] : 0;
        uint64_t sum = x + v;
        v = sum < x;
        r->d[i] = sum;
    }
    r->n = i;
}

static void add(num *r, const num *a, const num *b)
{
    const num *x = a->n >= b->n ? a : b;
    const num *y = a->n >= b->n ? b : a;
    int n = x->n;
    uint64_t carry;
    if (y->n == 0) {
        *r = *x;
        return;
    }
    carry = lc_add(r->d, x->d, x->n, y->d, y->n);
    r->d[n] = carry;
    r->n = n + (carry != 0);
}

/* r must not alias a or b */
static void mul(num *r, const num *a, const num *b)
{
    if (a->n == 0 || b->n == 0) {
        r->n = 0;
        return;
    }
    lc_mul(r->d, a->d, a->n, b->d, b->n);
    r->n = a->n + b->n;
    norm(r);
}

static void xor_(num *r, const num *a, const num *b)
{
    const num *x = a->n >= b->n ? a : b;
    const num *y = a->n >= b->n ? b : a;
    int i, n = x->n, k = y->n;
    for (i = 0; i < k; i++)
        r->d[i] = x->d[i] ^ y->d[i];
    for (; i < n; i++)
        r->d[i] = x->d[i];
    r->n = n;
    norm(r);
}

static void rshift(num *r, const num *a, unsigned bits)
{
    int limbs = (int)(bits / 64), i, n = a->n - limbs;
    unsigned rest = bits % 64;
    if (n <= 0) {
        r->n = 0;
        return;
    }
    for (i = 0; i < n; i++) {
        uint64_t v = a->d[i + limbs] >> rest;
        if (rest && i + 1 < n)
            v |= a->d[i + limbs + 1] << (64 - rest);
        r->d[i] = v;
    }
    r->n = n;
    norm(r);
}

/* r = a % m; r may alias a */
static void mod(num *r, const num *a, const num *m)
{
    if (a->n < m->n) {
        if (r != a)
            *r = *a;
        return;
    }
    lc_mod(r->d, a->d, a->n, m->d, m->n);
    r->n = m->n;
    norm(r);
}

/* ---------------------------------------------------------------- the hash */

/* int(str(a).translate(sbox)) */
static void translate(const ctx *c, num *r, const num *a)
{
    uint64_t cur[NL], v, out, scale;
    uint32_t chunk[NL * 3];
    int n = a->n, count = 0, i, k;

    memcpy(cur, a->d, (size_t)n * sizeof(uint64_t));
    while (n > 0) {
        chunk[count++] = lc_divrem_u32(cur, n, DEC_BASE);
        while (n > 0 && cur[n - 1] == 0)
            n--;
    }
    r->n = 0;
    if (count == 0) { /* str(0) == "0" */
        r->d[0] = c->dig[0];
        r->n = c->dig[0] != 0;
        return;
    }

    /* most significant chunk: only its significant digits */
    v = chunk[count - 1];
    out = 0;
    scale = 1;
    do {
        out += c->dig[v % 10] * scale;
        v /= 10;
        if (v)
            scale *= 10;
    } while (v);
    r->d[0] = out;
    r->n = out != 0;

    for (i = count - 2; i >= 0; i--) {
        v = chunk[i];
        out = 0;
        scale = 1;
        for (k = 0; k < DEC_DIGITS / 2; k++) {
            out += c->pair[v % 100] * scale;
            v /= 100;
            scale *= 100;
        }
        out += c->dig[v % 10] * scale; /* DEC_DIGITS is odd */
        {
            uint64_t carry = lc_mul_add_1(r->d, r->n, DEC_BASE, out);
            if (carry)
                r->d[r->n++] = carry;
        }
    }
}

/* ((h+1)*(p+s) ^ ((h+1)*(p+s) >> 1) ^ s) % m */
static void core(const ctx *c, num *r, const num *h, const num *s)
{
    num t, u, out, half;
    add_u64(&t, h, 1);
    add(&u, &c->p, s);
    mul(&out, &t, &u);
    rshift(&half, &out, 1);
    xor_(&out, &out, &half);
    xor_(&out, &out, s);
    mod(r, &out, &c->m);
}

static void ip_onebyte(const ctx *c, num *r, const num *h, const num *salt)
{
    num s;
    add_u64(&s, salt, 1);
    core(c, r, h, &s);
}

/* self.ip_onebyte_fold, light or max; r may alias h or salt */
static u2 to_u2(const num *a)
{
    return u2_make(a->n > 0 ? a->d[0] : 0, a->n > 1 ? a->d[1] : 0);
}

static void from_u2(num *r, u2 a)
{
    r->d[0] = a.lo;
    r->d[1] = a.hi;
    r->n = a.hi ? 2 : a.lo != 0;
}

static void fold(const ctx *c, num *r, const num *h, const num *salt)
{
    num s, s2, hh, x, t, y;

    if (c->has_fast && h->n <= 2 && salt->n <= 2 &&
        u2_fits(to_u2(h), c->fast.hbits) && u2_fits(to_u2(salt), c->fast.sbits)) {
        from_u2(r, lc_fast_fold(&c->fast, c->dig, c->max_mode, to_u2(h), to_u2(salt)));
        return;
    }
    add_u64(&s, salt, 1);
    core(c, &hh, h, &s);
    rshift(&t, &hh, c->sh);
    xor_(&hh, &hh, &t);

    xor_(&s2, &s, &hh);
    translate(c, &x, &hh);
    mul(&y, &s2, &c->p);
    xor_(&x, &x, &y);
    mod(&x, &x, &c->m);

    if (c->max_mode) {
        add_u64(&s, &s2, 1);
        core(c, &y, &x, &s);
        x = y;
    }
    rshift(&t, &x, c->sh);
    xor_(&x, &x, &t);
    mod(r, &x, &c->m);
}

/* mulbyte with fold=True when every value stays in the fast range */
static int mulbyte_fast(const ctx *c, num *out, const uint8_t *data,
                        Py_ssize_t len, int endfold)
{
    u2 acc = {0, 0}, salt = {0, 0};
    Py_ssize_t i = 0, k, take;
    unsigned long count = 0;

    while (i < len) {
        u2 h = {1, 0}; /* the 0x01 prefix */
        take = len - i < c->chunk ? len - i : c->chunk;
        for (k = 0; k < take; k++) {
            h.hi = (h.hi << 8) | (h.lo >> 56);
            h.lo = (h.lo << 8) | data[i + k];
        }
        i += take;
        acc = u2_add(lc_fast_fold(&c->fast, c->dig, c->max_mode, h, salt), salt);
        salt = acc;
        if ((++count & 0x3FFF) == 0 && PyErr_CheckSignals())
            return -1;
    }
    if (endfold && u2_fits(acc, c->fast.hbits)) {
        acc = lc_fast_fold(&c->fast, c->dig, c->max_mode, acc, acc);
        from_u2(out, acc);
    } else {
        from_u2(out, acc);
        if (endfold)
            fold(c, out, out, out);
    }
    return 0;
}

static int mulbyte_core(const ctx *c, num *out, const uint8_t *data,
                        Py_ssize_t len, int use_fold, int endfold)
{
    num acc, h, t, zero;
    Py_ssize_t i, take;
    unsigned long count = 0;

    if (c->has_fast && use_fold && len < ((Py_ssize_t)1 << 30))
        return mulbyte_fast(c, out, data, len, endfold);
    zero.n = 0;
    take = len < c->chunk ? len : c->chunk;
    from_chunk(&h, data, take);
    if (use_fold)
        fold(c, &acc, &h, &zero);
    else
        ip_onebyte(c, &acc, &h, &zero);

    for (i = take; i < len; i += take) {
        take = len - i < c->chunk ? len - i : c->chunk;
        from_chunk(&h, data + i, take);
        if (use_fold)
            fold(c, &t, &h, &acc);
        else
            ip_onebyte(c, &t, &h, &acc);
        add(&acc, &t, &acc);
        if ((++count & 0x3FFF) == 0 && PyErr_CheckSignals())
            return -1;
    }
    if (endfold)
        fold(c, out, &acc, &acc);
    else
        *out = acc;
    return 0;
}

/* ---------------------------------------------------------------- Python glue */

static int num_from_pylong(num *a, PyObject *o)
{
    PyObject *b = PyObject_CallMethod(o, "to_bytes", "is", INT_BYTES, "little");
    if (!b)
        return -1;
    from_le(a, (const uint8_t *)PyBytes_AS_STRING(b), PyBytes_GET_SIZE(b));
    Py_DECREF(b);
    return 0;
}

static PyObject *pylong_from_num(const num *a)
{
    uint8_t le[NL * LIMB_BYTES];
    Py_ssize_t i, len = (Py_ssize_t)a->n * LIMB_BYTES;
    for (i = 0; i < len; i++)
        le[i] = byte_at(a, i);
    return PyObject_CallMethod((PyObject *)&PyLong_Type, "from_bytes", "y#s",
                               (const char *)le, len, "little");
}

/* cfg = (p, intr, sbox digits as bytes of 0..9, max_mode, chunk_size) */
static u2 to_u2(const num *a);

static int load_ctx(ctx *c, PyObject *cfg)
{
    PyObject *p, *m;
    const char *table;
    Py_ssize_t table_len;
    int i;

    if (!PyArg_ParseTuple(cfg, "O!O!y#ii", &PyLong_Type, &p, &PyLong_Type, &m,
                          &table, &table_len, &c->max_mode, &c->chunk))
        return -1;
    if (num_from_pylong(&c->p, p) || num_from_pylong(&c->m, m))
        return -1;
    if (table_len != 10 || bit_length(&c->m) < 2 || c->chunk < 1 ||
        c->chunk > INT_BYTES - 1) {
        PyErr_SetString(PyExc_ValueError, "invalid hash configuration");
        return -1;
    }
    for (i = 0; i < 10; i++) {
        if ((uint8_t)table[i] > 9) {
            PyErr_SetString(PyExc_ValueError, "invalid S-box");
            return -1;
        }
        c->dig[i] = (uint8_t)table[i];
    }
    for (i = 0; i < 100; i++)
        c->pair[i] = (uint8_t)(c->dig[i / 10] * 10 + c->dig[i % 10]);
    c->sh = (unsigned)(bit_length(&c->m) >> 1);
    {
        size_t bits = bit_length(&c->m);
        int natural = bits > 8 ? (int)((bits - 1) / 8) : 1;
        int below = c->p.n < c->m.n ||
                    (c->p.n == c->m.n && (c->p.n == 0 || c->p.d[c->p.n - 1] < c->m.d[c->m.n - 1]));
        c->has_fast = bits >= 4 && bits <= 84 && c->chunk == natural && below;
        if (c->has_fast)
            lc_fast_init(&c->fast, to_u2(&c->p), to_u2(&c->m), c->dig);
    }
    return 0;
}

/* The hash state is parsed once into an immutable capsule. */
#define CTX_NAME "lecatchulib.ctx"

static void ctx_free(PyObject *capsule)
{
    PyMem_Free(PyCapsule_GetPointer(capsule, CTX_NAME));
}

static PyObject *py_context(PyObject *self, PyObject *args)
{
    PyObject *capsule;
    ctx *c = PyMem_Malloc(sizeof(*c));
    if (!c)
        return PyErr_NoMemory();
    if (load_ctx(c, args) || !(capsule = PyCapsule_New(c, CTX_NAME, ctx_free))) {
        PyMem_Free(c);
        return NULL;
    }
    return capsule;
}

static PyObject *py_mulbyte(PyObject *self, PyObject *args)
{
    PyObject *cfg, *res = NULL;
    Py_buffer data;
    int use_fold, endfold;
    const ctx *c;
    num out;

    if (!PyArg_ParseTuple(args, "O!y*pp", &PyCapsule_Type, &cfg, &data,
                          &use_fold, &endfold))
        return NULL;
    if (data.len == 0)
        PyErr_SetString(PyExc_ValueError, "No inputs.");
    else if ((c = PyCapsule_GetPointer(cfg, CTX_NAME)) &&
             !mulbyte_core(c, &out, data.buf, data.len, use_fold, endfold))
        res = pylong_from_num(&out);
    PyBuffer_Release(&data);
    return res;
}

/* mulbyte_digest (block=0) and mulbyte_digest_block (block=1) */
static PyObject *digest(PyObject *args, int block)
{
    PyObject *cfg, *res = NULL;
    Py_buffer data;
    int use_fold, endfold, ff;
    Py_ssize_t size, done = 0, i = 0, step, take, j;
    const ctx *c;
    num state, co, salt;
    uint8_t *out;

    if (!PyArg_ParseTuple(args, "O!y*ppnp", &PyCapsule_Type, &cfg, &data,
                          &use_fold, &endfold, &size, &ff))
        return NULL;
    if (data.len == 0 || size < 0) {
        PyErr_SetString(PyExc_ValueError, "No inputs.");
        goto end;
    }
    if (!(c = PyCapsule_GetPointer(cfg, CTX_NAME)) ||
        mulbyte_core(c, &state, data.buf, data.len, use_fold, endfold))
        goto end;
    if (ff)
        co = state;
    else
        co.n = 0;

    res = PyBytes_FromStringAndSize(NULL, size);
    if (!res)
        goto end;
    out = (uint8_t *)PyBytes_AS_STRING(res);
    step = (Py_ssize_t)((bit_length(&c->m) - 1) / 8);
    if (step < 1)
        step = 1;

    while (done < size) {
        add_u64(&salt, &co, (uint64_t)i);
        fold(c, &state, &state, &salt);
        if (block) {
            take = size - done < step ? size - done : step;
            for (j = 0; j < take; j++) /* big endian of the low bytes */
                out[done + j] = byte_at(&state, take - 1 - j);
            done += take;
        } else {
            out[done++] = byte_at(&state, 0);
        }
        if ((++i & 0x3FFF) == 0 && PyErr_CheckSignals()) {
            Py_CLEAR(res);
            break;
        }
    }
end:
    PyBuffer_Release(&data);
    return res;
}

static PyObject *py_digest(PyObject *self, PyObject *args)
{
    return digest(args, 0);
}

static PyObject *py_digest_block(PyObject *self, PyObject *args)
{
    return digest(args, 1);
}

/* big endian, fixed width, like int.to_bytes(width, "big") */
static int to_be(const num *a, uint8_t *out, Py_ssize_t width)
{
    Py_ssize_t i;
    if ((Py_ssize_t)((bit_length(a) + 7) / 8) > width) {
        PyErr_SetString(PyExc_OverflowError, "int too big to convert");
        return -1;
    }
    for (i = 0; i < width; i++)
        out[width - 1 - i] = byte_at(a, i);
    return 0;
}

/* raw_encrypt (sign=+1) and raw_decrypt (sign=-1), including key_stream */
static PyObject *py_crypt(PyObject *self, PyObject *args)
{
    PyObject *cfg, *res = NULL;
    Py_buffer data, key;
    Py_ssize_t interval, idx, width, step = 0;
    int sign, use_fold, endfold;
    const ctx *c;
    num key_now, key_out;
    uint8_t pair[2 * (INT_BYTES + 1)], *out;
    const uint8_t *in;

    if (!PyArg_ParseTuple(args, "O!y*y*nippn", &PyCapsule_Type, &cfg, &data, &key,
                          &interval, &sign, &use_fold, &endfold, &width))
        return NULL;
    if (interval < 1 || width < 1 || width > INT_BYTES + 1 || key.len == 0) {
        PyErr_SetString(PyExc_ValueError, "invalid key stream arguments");
        goto end;
    }
    if (!(c = PyCapsule_GetPointer(cfg, CTX_NAME)) ||
        mulbyte_core(c, &key_now, key.buf, key.len, use_fold, endfold) ||
        to_be(&key_now, pair, width))
        goto end;

    res = PyBytes_FromStringAndSize(NULL, data.len);
    if (!res)
        goto end;
    out = (uint8_t *)PyBytes_AS_STRING(res);
    in = data.buf;
    key_out = key_now;

    for (idx = 0; idx < data.len; idx++) {
        uint8_t ks;
        if (interval == 1) {
            if (to_be(&key_now, pair + width, width) ||
                mulbyte_core(c, &key_now, pair, 2 * width, use_fold, endfold))
                goto fail;
            ks = byte_at(&key_now, 0);
        } else {
            if (idx > 0) {
                if (++step == interval) {
                    step = 0;
                    if (to_be(&key_now, pair + width, width) ||
                        mulbyte_core(c, &key_now, pair, 2 * width, use_fold,
                                     endfold))
                        goto fail;
                    key_out = key_now;
                }
                fold(c, &key_out, &key_out, &key_now);
            }
            ks = byte_at(&key_out, 0);
        }
        out[idx] = (uint8_t)(sign > 0 ? in[idx] + ks : in[idx] - ks);
        if ((idx & 0xFFF) == 0xFFF && PyErr_CheckSignals())
            goto fail;
    }
    goto end;
fail:
    Py_CLEAR(res);
end:
    PyBuffer_Release(&data);
    PyBuffer_Release(&key);
    return res;
}

static int is_two(const uint64_t *a, int n)
{
    int i;
    for (i = 1; i < n; i++)
        if (a[i])
            return 0;
    return a[0] == 2;
}

/* Fixed-base comb for 2^e mod a 2048 bit modulus: 8 teeth, 256 bit spacing. */
static struct {
    int ready;
    uint64_t m[32], inv, table[256][32];
} comb;

/* Builds the table once for the first modulus seen; nonzero for any other. */
static int comb_prepare(const uint64_t *m)
{
    uint64_t rr[32], g[32] = {0}, one[32] = {0}, inv = m[0];
    int i, j, k;

    if (comb.ready)
        return memcmp(comb.m, m, sizeof(comb.m)) != 0;
    for (i = 0; i < 6; i++)
        inv *= 2 - m[0] * inv;
    comb.inv = 0 - inv;
    memcpy(comb.m, m, sizeof(comb.m));
    one[0] = 1;
    g[0] = 2;
    lc_rr(rr, m, 32);
    lc_montmul(comb.table[0], one, rr, m, comb.inv, 32);
    lc_montmul(g, g, rr, m, comb.inv, 32);
    for (k = 0; k < 8; k++) {
        for (j = 0; j < (1 << k); j++)
            lc_montmul(comb.table[(1 << k) + j], comb.table[j], g, m, comb.inv, 32);
        for (i = 0; i < 256 && k < 7; i++)
            lc_montmul(g, g, g, m, comb.inv, 32);
    }
    comb.ready = 1;
    return 0;
}

static void comb_powm(uint64_t *r, const uint64_t *e)
{
    uint64_t acc[32], one[32] = {1};
    int i, k;
    memcpy(acc, comb.table[0], sizeof(acc));
    for (i = 255; i >= 0; i--) {
        unsigned idx = 0;
        for (k = 0; k < 8; k++) {
            int bit = i + 256 * k;
            idx |= (unsigned)((e[bit / 64] >> (bit % 64)) & 1) << k;
        }
        lc_montmul(acc, acc, acc, comb.m, comb.inv, 32);
        lc_montmul(acc, acc, comb.table[idx], comb.m, comb.inv, 32);
    }
    lc_montmul(r, acc, one, comb.m, comb.inv, 32);
}

/* Jacobi symbol (a/n) for a < n, n odd; both little endian byte strings */
static PyObject *py_jacobi(PyObject *self, PyObject *args)
{
    uint64_t a[LC_MOD_LIMBS] = {0}, b[LC_MOD_LIMBS] = {0};
    const char *ra, *rn;
    Py_ssize_t la, ln, i;
    int n, t;

    if (!PyArg_ParseTuple(args, "y#y#", &ra, &la, &rn, &ln))
        return NULL;
    if (la > LC_MOD_LIMBS * 8 || ln > LC_MOD_LIMBS * 8 || ln < 1 || !(rn[0] & 1)) {
        PyErr_SetString(PyExc_ValueError, "invalid jacobi operands");
        return NULL;
    }
    for (i = 0; i < la; i++)
        a[i / 8] |= (uint64_t)(uint8_t)ra[i] << (8 * (i % 8));
    for (i = 0; i < ln; i++)
        b[i / 8] |= (uint64_t)(uint8_t)rn[i] << (8 * (i % 8));
    n = (int)((ln + 7) / 8);
    t = lc_jacobi(a, b, n);
    return PyLong_FromLong(t);
}

/* pow(base, exp, mod) for 0 <= base < mod, odd mod, both up to 4096 bits */
static PyObject *py_powm(PyObject *self, PyObject *args)
{
    uint64_t v[3][LC_MOD_LIMBS], r[LC_MOD_LIMBS];
    const char *raw[3];
    Py_ssize_t len[3], i, k;
    uint8_t le[LC_MOD_LIMBS * 8];
    int n, en;

    if (!PyArg_ParseTuple(args, "y#y#y#", &raw[0], &len[0], &raw[1], &len[1],
                          &raw[2], &len[2]))
        return NULL;
    memset(v, 0, sizeof(v));
    for (k = 0; k < 3; k++) {
        if (len[k] > LC_MOD_LIMBS * 8) {
            PyErr_SetString(PyExc_ValueError, "operand too large");
            return NULL;
        }
        for (i = 0; i < len[k]; i++)
            v[k][i / 8] |= (uint64_t)(uint8_t)raw[k][i] << (8 * (i % 8));
    }
    n = (int)((len[2] + 7) / 8);
    while (n > 0 && v[2][n - 1] == 0)
        n--;
    en = (int)((len[1] + 7) / 8);
    if (n == 0 || !(v[2][0] & 1)) {
        PyErr_SetString(PyExc_ValueError, "modulus must be odd");
        return NULL;
    }
    if (n == 32 && en <= 32 && is_two(v[0], n) && !comb_prepare(v[2])) {
        comb_powm(r, v[1]); /* fixed base 2: precomputed table, GIL held */
    } else {
        Py_BEGIN_ALLOW_THREADS
        lc_powm(r, v[0], v[1], en, v[2], n);
        Py_END_ALLOW_THREADS
    }
    for (i = 0; i < 8 * (Py_ssize_t)n; i++)
        le[i] = (uint8_t)(r[i / 8] >> (8 * (i % 8)));
    return PyObject_CallMethod((PyObject *)&PyLong_Type, "from_bytes", "y#s",
                               (const char *)le, 8 * (Py_ssize_t)n, "little");
}

static PyMethodDef methods[] = {
    {"context", py_context, METH_VARARGS, NULL},
    {"mulbyte", py_mulbyte, METH_VARARGS, NULL},
    {"digest", py_digest, METH_VARARGS, NULL},
    {"digest_block", py_digest_block, METH_VARARGS, NULL},
    {"crypt", py_crypt, METH_VARARGS, NULL},
    {"jacobi", py_jacobi, METH_VARARGS, NULL},
    {"powm", py_powm, METH_VARARGS, NULL},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_speedups", "LeCatchu v10 C core", -1,
    methods, NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC PyInit__speedups(void)
{
    return PyModule_Create(&module);
}
