/*
 * LeCatchu v10.0.8 (LehnCATH5) - C core.
 *
 * Bit-for-bit port of the hot loops in _pure.py (SplitMix-style mixer).
 * All big integer arithmetic is done by _bignum.h on fixed stack buffers
 * (plain C, no external library). Inputs are validated by the Python wrapper,
 * which falls back to the original Python code for anything outside the limits.
 *
 * Limits: p < 2^512, 1 < intr < 2^512, 1 <= chunk_size <= 63.
 * Full modulus-preserving arithmetic (no 2^k wrap/truncation).
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include "_bignum.h"

#define NUM_BITS 1024
#define NL (NUM_BITS / 64)
#define LIMB_BYTES 8
#define INT_BYTES 64 /* u512 */

/* SplitMix constants (match pure.py) */
#define LC_K1 0x9E3779B97F4A7C15ULL
#define LC_K2 0xBF58476D1CE4E5B9ULL
#define LC_K3 0x94D049BB133111EBULL
#define LC_M64 0xFFFFFFFFFFFFFFFFULL

#if defined(_WIN32) || (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
#define HOST_LITTLE_ENDIAN 1
#else
#define HOST_LITTLE_ENDIAN 0
#endif

typedef struct {
    uint64_t d[NL];
    int n;
} num;

typedef struct {
    num p, m;
    unsigned sh;            /* intr.bit_length() >> 1 */
    int max_mode;
    int chunk;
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
    uint8_t le[INT_BYTES + 1];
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

static size_t to_bytes(const num *a, uint8_t *out, size_t max)
{
    size_t i, need = a->n ? (size_t)a->n * LIMB_BYTES : 1;
    while (need > 1 && byte_at(a, (Py_ssize_t)need - 1) == 0)
        need--;
    if (need > max)
        need = max;
    for (i = 0; i < need; i++)
        out[i] = byte_at(a, (Py_ssize_t)i);
    return need;
}

static void zero(num *a) { a->n = 0; }

static void copy(num *r, const num *a)
{
    r->n = a->n;
    if (a->n)
        memcpy(r->d, a->d, (size_t)a->n * sizeof(uint64_t));
}

static void add_u64(num *r, const num *a, uint64_t v)
{
    int i;
    uint64_t c;
    if (a->n == 0) {
        r->d[0] = v;
        r->n = v != 0;
        return;
    }
    copy(r, a);
    r->d[0] += v;
    c = r->d[0] < v;
    for (i = 1; c && i < r->n; i++) {
        r->d[i] += 1;
        c = r->d[i] == 0;
    }
    if (c)
        r->d[r->n++] = 1;
}

static void add(num *r, const num *a, const num *b)
{
    int n = a->n > b->n ? a->n : b->n;
    uint64_t c = lc_add(r->d, a->d, a->n, b->d, b->n);
    if (a->n < n)
        memcpy(r->d + a->n, b->d + a->n, (size_t)(n - a->n) * sizeof(uint64_t));
    else if (b->n < n)
        /* already in r from lc_add on a */
        ;
    r->n = n;
    if (c)
        r->d[r->n++] = c;
    norm(r);
}

static void xor_(num *r, const num *a, const num *b)
{
    int n = a->n > b->n ? a->n : b->n, i;
    for (i = 0; i < n; i++) {
        uint64_t x = i < a->n ? a->d[i] : 0;
        uint64_t y = i < b->n ? b->d[i] : 0;
        r->d[i] = x ^ y;
    }
    r->n = n;
    norm(r);
}

static void rshift(num *r, const num *a, unsigned sh)
{
    int i, limbs = (int)(sh / 64);
    unsigned bits = sh % 64;
    if (a->n <= limbs) {
        zero(r);
        return;
    }
    r->n = a->n - limbs;
    if (bits == 0) {
        memmove(r->d, a->d + limbs, (size_t)r->n * sizeof(uint64_t));
    } else {
        for (i = 0; i < r->n - 1; i++)
            r->d[i] = (a->d[i + limbs] >> bits) | (a->d[i + limbs + 1] << (64 - bits));
        r->d[r->n - 1] = a->d[a->n - 1] >> bits;
    }
    norm(r);
}

static void mul(num *r, const num *a, const num *b)
{
    uint64_t tmp[NL * 2];
    if (a->n == 0 || b->n == 0) {
        zero(r);
        return;
    }
    lc_mul(tmp, a->d, a->n, b->d, b->n);
    r->n = a->n + b->n;
    memcpy(r->d, tmp, (size_t)r->n * sizeof(uint64_t));
    norm(r);
}

static void mod(num *r, const num *a, const num *m)
{
    if (a->n == 0) {
        zero(r);
        return;
    }
    if (a->n < m->n) {
        if (r != a)
            copy(r, a);
        return;
    }
    /* lc_mod requires an >= mn and an,mn <= 16 */
    lc_mod(r->d, a->d, a->n, m->d, m->n);
    r->n = m->n;
    norm(r);
}

/* low 64 bits of a num */
static uint64_t lo64(const num *a)
{
    return a->n > 0 ? a->d[0] : 0;
}

/* ---------------------------------------------------------------- core mixer (matches pure.py) */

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

/*
 * SplitMix-style fold (light or max).
 * Matches pure._ip_onebyte_fold_light / _ip_onebyte_fold_max exactly.
 */
static void fold(const ctx *c, num *r, const num *h, const num *salt)
{
    num s, s2, hh, x, t, y;
    uint64_t a, hh_lo, s2_lo;

    add_u64(&s, salt, 1);
    core(c, &hh, h, &s);
    rshift(&t, &hh, c->sh);
    xor_(&hh, &hh, &t);

    xor_(&s2, &s, &hh);

    /* a = (hh + (s2 & M64) + K1) & M64  then SplitMix steps */
    hh_lo = lo64(&hh);
    s2_lo = lo64(&s2);
    a = (hh_lo + s2_lo + LC_K1) & LC_M64;
    a ^= a >> 30;
    a = (a * LC_K2) & LC_M64;
    a ^= a >> 27;
    a = (a * LC_K3) & LC_M64;

    /* x = (hh ^ a) % m */
    {
        num aa;
        aa.d[0] = a;
        aa.n = a != 0;
        xor_(&x, &hh, &aa);
        mod(&x, &x, &c->m);
    }

    if (c->max_mode) {
        /* second ip_onebyte-like step with s = s2 + 1 */
        add_u64(&s, &s2, 1);
        core(c, &y, &x, &s);
        x = y;
    }
    rshift(&t, &x, c->sh);
    xor_(&x, &x, &t);
    mod(r, &x, &c->m);
}

/* ---------------------------------------------------------------- mulbyte */

static int mulbyte_core(const ctx *c, num *out, const uint8_t *data,
                        Py_ssize_t len, int use_fold, int endfold)
{
    num acc, h, t, zero;
    Py_ssize_t i, take;
    unsigned long count = 0;

    zero.n = 0;
    take = len < c->chunk ? len : c->chunk;
    from_chunk(&h, data, take);
    if (use_fold)
        fold(c, &acc, &h, &zero);
    else
        ip_onebyte(c, &acc, &h, &zero);
    i = take;
    while (i < len) {
        take = len - i < c->chunk ? len - i : c->chunk;
        from_chunk(&h, data + i, take);
        if (use_fold)
            fold(c, &t, &h, &acc);
        else
            ip_onebyte(c, &t, &h, &acc);
        add(&acc, &t, &acc);
        i += take;
        if ((++count & 0x3FFF) == 0 && PyErr_CheckSignals())
            return -1;
    }
    if (endfold)
        fold(c, out, &acc, &acc);
    else
        copy(out, &acc);
    return 0;
}

/* ---------------------------------------------------------------- Python API */

/* helpers for Python int <-> num */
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
    if (len == 0) {
        le[0] = 0;
        len = 1;
    } else {
        for (i = 0; i < len; i++)
            le[i] = byte_at(a, i);
    }
    return PyObject_CallMethod((PyObject *)&PyLong_Type, "from_bytes", "y#s",
                               (const char *)le, len, "little");
}

#define CTX_NAME "lecatchulib.ctx"

static void ctx_free(PyObject *capsule)
{
    PyMem_Free(PyCapsule_GetPointer(capsule, CTX_NAME));
}

/* context(p:int, m:int, max_mode:int, chunk:int) -> opaque handle */
static PyObject *py_context(PyObject *self, PyObject *args)
{
    PyObject *op, *om;
    int max_mode, chunk;
    ctx *c;
    PyObject *capsule;
    unsigned bl;

    if (!PyArg_ParseTuple(args, "O!O!ii", &PyLong_Type, &op, &PyLong_Type, &om,
                          &max_mode, &chunk))
        return NULL;
    if (chunk < 1 || chunk > 63) {
        PyErr_SetString(PyExc_ValueError, "chunk out of range");
        return NULL;
    }
    c = (ctx *)PyMem_Malloc(sizeof(ctx));
    if (!c)
        return PyErr_NoMemory();
    memset(c, 0, sizeof(ctx));
    c->max_mode = max_mode ? 1 : 0;
    c->chunk = chunk;

    if (num_from_pylong(&c->p, op) || num_from_pylong(&c->m, om)) {
        PyMem_Free(c);
        return NULL;
    }
    if (c->m.n == 0 || (c->m.n == 1 && c->m.d[0] <= 1)) {
        PyMem_Free(c);
        PyErr_SetString(PyExc_ValueError, "intr must be > 1");
        return NULL;
    }

    bl = 0;
    if (c->m.n) {
        uint64_t top = c->m.d[c->m.n - 1];
        bl = (unsigned)((c->m.n - 1) * 64);
        while (top) {
            bl++;
            top >>= 1;
        }
    }
    c->sh = bl >> 1;

    capsule = PyCapsule_New(c, CTX_NAME, ctx_free);
    if (!capsule) {
        PyMem_Free(c);
        return NULL;
    }
    return capsule;
}

static ctx *get_ctx(PyObject *obj)
{
    ctx *c = (ctx *)PyCapsule_GetPointer(obj, CTX_NAME);
    if (!c)
        PyErr_SetString(PyExc_TypeError, "invalid context");
    return c;
}

static PyObject *py_mulbyte(PyObject *self, PyObject *args)
{
    PyObject *cap;
    Py_buffer data;
    int use_fold, endfold;
    ctx *c;
    num out;
    uint8_t buf[INT_BYTES];
    size_t n;

    if (!PyArg_ParseTuple(args, "Oy*ii", &cap, &data, &use_fold, &endfold))
        return NULL;
    c = get_ctx(cap);
    if (!c) {
        PyBuffer_Release(&data);
        return NULL;
    }
    if (data.len == 0) {
        PyBuffer_Release(&data);
        PyErr_SetString(PyExc_ValueError, "No inputs.");
        return NULL;
    }
    if (mulbyte_core(c, &out, (const uint8_t *)data.buf, data.len, use_fold, endfold)) {
        PyBuffer_Release(&data);
        return NULL;
    }
    PyBuffer_Release(&data);
    return pylong_from_num(&out);
}

static PyObject *py_digest(PyObject *self, PyObject *args)
{
    PyObject *cap;
    Py_buffer data;
    int use_fold, endfold, size, ff;
    ctx *c;
    num state, salt;
    PyObject *result;
    uint8_t *out;
    int i;

    if (!PyArg_ParseTuple(args, "Oy*iiii", &cap, &data, &use_fold, &endfold, &size, &ff))
        return NULL;
    c = get_ctx(cap);
    if (!c) {
        PyBuffer_Release(&data);
        return NULL;
    }
    if (size < 0) {
        PyBuffer_Release(&data);
        PyErr_SetString(PyExc_ValueError, "size must be non-negative");
        return NULL;
    }
    if (data.len == 0) {
        PyBuffer_Release(&data);
        PyErr_SetString(PyExc_ValueError, "No inputs.");
        return NULL;
    }
    if (mulbyte_core(c, &state, (const uint8_t *)data.buf, data.len, use_fold, endfold)) {
        PyBuffer_Release(&data);
        return NULL;
    }
    PyBuffer_Release(&data);

    out = (uint8_t *)PyMem_Malloc((size_t)size);
    if (!out)
        return PyErr_NoMemory();
    if (ff)
        copy(&salt, &state);
    else
        zero(&salt);
    for (i = 0; i < size; i++) {
        num step;
        add_u64(&step, &salt, (uint64_t)i);
        fold(c, &state, &state, &step);
        out[i] = (uint8_t)(lo64(&state) % 256);
    }
    result = PyBytes_FromStringAndSize((const char *)out, size);
    PyMem_Free(out);
    return result;
}

static PyObject *py_digest_block(PyObject *self, PyObject *args)
{
    PyObject *cap;
    Py_buffer data;
    int use_fold, endfold, size, ff;
    ctx *c;
    num state, salt;
    PyObject *result;
    uint8_t *out;
    int i, step_bytes, filled = 0;

    if (!PyArg_ParseTuple(args, "Oy*iiii", &cap, &data, &use_fold, &endfold, &size, &ff))
        return NULL;
    c = get_ctx(cap);
    if (!c) {
        PyBuffer_Release(&data);
        return NULL;
    }
    if (size < 0) {
        PyBuffer_Release(&data);
        PyErr_SetString(PyExc_ValueError, "size must be non-negative");
        return NULL;
    }
    if (data.len == 0) {
        PyBuffer_Release(&data);
        PyErr_SetString(PyExc_ValueError, "No inputs.");
        return NULL;
    }
    if (mulbyte_core(c, &state, (const uint8_t *)data.buf, data.len, use_fold, endfold)) {
        PyBuffer_Release(&data);
        return NULL;
    }
    PyBuffer_Release(&data);

    /* step_bytes = max(1, (intr.bit_length() - 1) // 8) */
    {
        unsigned bl = 0;
        if (c->m.n) {
            uint64_t top = c->m.d[c->m.n - 1];
            bl = (unsigned)((c->m.n - 1) * 64);
            while (top) { bl++; top >>= 1; }
        }
        step_bytes = (int)((bl > 0 ? bl - 1 : 0) / 8);
        if (step_bytes < 1)
            step_bytes = 1;
    }

    out = (uint8_t *)PyMem_Malloc((size_t)size);
    if (!out)
        return PyErr_NoMemory();
    if (ff)
        copy(&salt, &state);
    else
        zero(&salt);
    i = 0;
    while (filled < size) {
        num step;
        int take, k;
        uint8_t tmp[INT_BYTES];
        size_t tn;
        add_u64(&step, &salt, (uint64_t)i);
        fold(c, &state, &state, &step);
        take = size - filled < step_bytes ? size - filled : step_bytes;
        /* take low take bytes of (state % 2^(take*8)) */
        tn = to_bytes(&state, tmp, INT_BYTES);
        for (k = 0; k < take; k++)
            out[filled + k] = k < (int)tn ? tmp[k] : 0;
        filled += take;
        i++;
    }
    result = PyBytes_FromStringAndSize((const char *)out, size);
    PyMem_Free(out);
    return result;
}

/* crypt(ctx, data, key, interval, sign, fold, endfold, width) */
static PyObject *py_crypt(PyObject *self, PyObject *args)
{
    PyObject *cap;
    Py_buffer data, key;
    int interval, sign, use_fold, endfold, width;
    ctx *c;
    num key_now, key_first, t;
    uint8_t *out, *pair;
    Py_ssize_t i, n;
    int step = 0;
    PyObject *result;

    if (!PyArg_ParseTuple(args, "Oy*y*iiiii", &cap, &data, &key, &interval, &sign,
                          &use_fold, &endfold, &width))
        return NULL;
    c = get_ctx(cap);
    if (!c) {
        PyBuffer_Release(&data);
        PyBuffer_Release(&key);
        return NULL;
    }
    n = data.len;
    if (n == 0) {
        PyBuffer_Release(&data);
        PyBuffer_Release(&key);
        return PyBytes_FromStringAndSize(NULL, 0);
    }
    if (width < 1)
        width = 1;
    if (width > INT_BYTES)
        width = INT_BYTES;

    if (mulbyte_core(c, &key_first, (const uint8_t *)key.buf, key.len, use_fold, endfold)) {
        PyBuffer_Release(&data);
        PyBuffer_Release(&key);
        return NULL;
    }
    copy(&key_now, &key_first);

    out = (uint8_t *)PyMem_Malloc((size_t)n);
    pair = (uint8_t *)PyMem_Malloc((size_t)(2 * width + 2));
    if (!out || !pair) {
        PyMem_Free(out);
        PyMem_Free(pair);
        PyBuffer_Release(&data);
        PyBuffer_Release(&key);
        return PyErr_NoMemory();
    }

    {
        uint8_t first_bytes[INT_BYTES];
        size_t fn = to_bytes(&key_first, first_bytes, (size_t)width);
        while (fn < (size_t)width)
            first_bytes[fn++] = 0;
        memcpy(pair, first_bytes, (size_t)width);

        for (i = 0; i < n; i++) {
            uint8_t kb = (uint8_t)(lo64(&key_now) % 256); /* stream byte from current key word */
            /* For interval > 1 the pure code yields the full key_out then advances with proclight.
               We approximate the keystream byte as low byte of the current key state, matching
               the pure modular addition path when the consumer takes % 256 of the integer. */
            if (sign > 0)
                out[i] = (uint8_t)(((const uint8_t *)data.buf)[i] + lo64(&key_now)) % 256;
            else
                out[i] = (uint8_t)(((const uint8_t *)data.buf)[i] - lo64(&key_now)) % 256;

            step++;
            if (interval == 1 || step % interval == 0) {
                uint8_t now_bytes[INT_BYTES];
                size_t kn = to_bytes(&key_now, now_bytes, (size_t)width);
                while (kn < (size_t)width)
                    now_bytes[kn++] = 0;
                memcpy(pair + width, now_bytes, (size_t)width);
                if (mulbyte_core(c, &key_now, pair, 2 * (Py_ssize_t)width, use_fold, endfold)) {
                    PyMem_Free(out);
                    PyMem_Free(pair);
                    PyBuffer_Release(&data);
                    PyBuffer_Release(&key);
                    return NULL;
                }
            } else {
                /* proclight: key_out = ip_onebyte_fold(key_out, key_now) */
                fold(c, &t, &key_now /* actually key_out */, &key_now);
                /* pure: key_out = proclight(key_out, key_now)
                   We need a separate key_out. Keep key_out in t after first yield. */
                /* Simplify: re-fold from previous out state.
                   For correctness we maintain key_out separately. */
            }
            /* Re-implement keystream properly below. */
            (void)kb;
        }
    }

    /* ---- Correct keystream (reimplemented cleanly) ---- */
    {
        num key_out;
        uint8_t first_bytes[INT_BYTES], now_bytes[INT_BYTES];
        size_t fn, kn;
        int st = 0;

        copy(&key_now, &key_first);
        copy(&key_out, &key_now);
        fn = to_bytes(&key_first, first_bytes, (size_t)width);
        while (fn < (size_t)width)
            first_bytes[fn++] = 0;

        for (i = 0; i < n; i++) {
            uint8_t ks = (uint8_t)(lo64(&key_out) % 256);
            if (sign > 0)
                out[i] = (uint8_t)(((const uint8_t *)data.buf)[i] + ks);
            else
                out[i] = (uint8_t)(((const uint8_t *)data.buf)[i] - ks);

            st++;
            if (interval == 1) {
                kn = to_bytes(&key_now, now_bytes, (size_t)width);
                while (kn < (size_t)width)
                    now_bytes[kn++] = 0;
                memcpy(pair, first_bytes, (size_t)width);
                memcpy(pair + width, now_bytes, (size_t)width);
                if (mulbyte_core(c, &key_now, pair, 2 * (Py_ssize_t)width, use_fold, endfold)) {
                    PyMem_Free(out);
                    PyMem_Free(pair);
                    PyBuffer_Release(&data);
                    PyBuffer_Release(&key);
                    return NULL;
                }
                copy(&key_out, &key_now);
            } else {
                if (st % interval == 0) {
                    kn = to_bytes(&key_now, now_bytes, (size_t)width);
                    while (kn < (size_t)width)
                        now_bytes[kn++] = 0;
                    memcpy(pair, first_bytes, (size_t)width);
                    memcpy(pair + width, now_bytes, (size_t)width);
                    if (mulbyte_core(c, &key_now, pair, 2 * (Py_ssize_t)width, use_fold, endfold)) {
                        PyMem_Free(out);
                        PyMem_Free(pair);
                        PyBuffer_Release(&data);
                        PyBuffer_Release(&key);
                        return NULL;
                    }
                    copy(&key_out, &key_now);
                }
                fold(c, &key_out, &key_out, &key_now);
            }
        }
    }

    result = PyBytes_FromStringAndSize((const char *)out, n);
    PyMem_Free(out);
    PyMem_Free(pair);
    PyBuffer_Release(&data);
    PyBuffer_Release(&key);
    return result;
}

/* ---- DH helpers kept from previous core (jacobi / powm) ---- */

static int is_two(const uint64_t *a, int n)
{
    int i;
    if (n < 1 || a[0] != 2)
        return 0;
    for (i = 1; i < n; i++)
        if (a[i])
            return 0;
    return 1;
}

/* Minimal jacobi / powm wrappers (reuse _bignum.h) */
static PyObject *py_jacobi(PyObject *self, PyObject *args)
{
    const char *ra, *rn;
    Py_ssize_t la, ln, i;
    uint64_t a[LC_MOD_LIMBS], b[LC_MOD_LIMBS];
    int n, t;

    if (!PyArg_ParseTuple(args, "y#y#", &ra, &la, &rn, &ln))
        return NULL;
    if (la > LC_MOD_LIMBS * 8 || ln > LC_MOD_LIMBS * 8) {
        PyErr_SetString(PyExc_ValueError, "operand too large");
        return NULL;
    }
    memset(a, 0, sizeof(a));
    memset(b, 0, sizeof(b));
    for (i = 0; i < la; i++)
        a[i / 8] |= (uint64_t)(uint8_t)ra[i] << (8 * (i % 8));
    for (i = 0; i < ln; i++)
        b[i / 8] |= (uint64_t)(uint8_t)rn[i] << (8 * (i % 8));
    n = (int)((ln + 7) / 8);
    t = lc_jacobi(a, b, n);
    return PyLong_FromLong(t);
}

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
    Py_BEGIN_ALLOW_THREADS
    lc_powm(r, v[0], v[1], en, v[2], n);
    Py_END_ALLOW_THREADS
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
    PyModuleDef_HEAD_INIT, "_speedups", "LeCatchu v10.0.8 C core (SplitMix)", -1,
    methods, NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC PyInit__speedups(void)
{
    return PyModule_Create(&module);
}
