#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <string.h>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

#define U512_LIMBS 8
#define U2048_LIMBS 32
#define DH_LEN_BYTES 256

static inline void mul64_wide(uint64_t a, uint64_t b, uint64_t *hi, uint64_t *lo) {
#if defined(_MSC_VER) && defined(_M_X64)
    *lo = _umul128(a, b, hi);
#elif defined(__SIZEOF_INT128__)
    __uint128_t prod = (__uint128_t)a * (__uint128_t)b;
    *lo = (uint64_t)prod;
    *hi = (uint64_t)(prod >> 64);
#else
    uint64_t a_lo = a & 0xFFFFFFFFULL, a_hi = a >> 32;
    uint64_t b_lo = b & 0xFFFFFFFFULL, b_hi = b >> 32;
    uint64_t p0 = a_lo * b_lo;
    uint64_t p1 = a_lo * b_hi;
    uint64_t p2 = a_hi * b_lo;
    uint64_t p3 = a_hi * b_hi;
    uint64_t mid = (p0 >> 32) + (p1 & 0xFFFFFFFFULL) + (p2 & 0xFFFFFFFFULL);
    *lo = (mid << 32) | (p0 & 0xFFFFFFFFULL);
    *hi = p3 + (p1 >> 32) + (p2 >> 32) + (mid >> 32);
#endif
}

typedef struct {
    uint64_t w[U512_LIMBS];
} u512_t;

static void u512_zero(u512_t *a) {
    memset(a->w, 0, sizeof(a->w));
}

static void u512_from_u64(u512_t *a, uint64_t v) {
    u512_zero(a);
    a->w[0] = v;
}

static int u512_cmp(const u512_t *a, const u512_t *b) {
    for (int i = U512_LIMBS - 1; i >= 0; --i) {
        if (a->w[i] < b->w[i]) return -1;
        if (a->w[i] > b->w[i]) return 1;
    }
    return 0;
}

static void u512_add_wrap(u512_t *dst, const u512_t *a, const u512_t *b) {
    uint64_t c = 0;
    for (int i = 0; i < U512_LIMBS; ++i) {
        uint64_t s1 = a->w[i] + b->w[i];
        uint64_t c1 = (s1 < a->w[i]) ? 1ULL : 0ULL;
        uint64_t s2 = s1 + c;
        uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
        dst->w[i] = s2;
        c = c1 | c2;
    }
}

static void u512_xor(u512_t *dst, const u512_t *a, const u512_t *b) {
    for (int i = 0; i < U512_LIMBS; ++i) dst->w[i] = a->w[i] ^ b->w[i];
}

static void u512_shr(u512_t *dst, const u512_t *a, unsigned shift) {
    if (shift >= 512) {
        u512_zero(dst);
        return;
    }
    unsigned limb_shift = shift / 64;
    unsigned bit_shift = shift % 64;
    u512_t tmp;
    u512_zero(&tmp);
    for (int i = 0; i < U512_LIMBS; ++i) {
        unsigned src = (unsigned)i + limb_shift;
        if (src < U512_LIMBS) {
            uint64_t v = a->w[src] >> bit_shift;
            if (bit_shift && src + 1 < U512_LIMBS) {
                v |= a->w[src + 1] << (64 - bit_shift);
            }
            tmp.w[i] = v;
        }
    }
    *dst = tmp;
}

static void u512_mul_trunc(u512_t *dst, const u512_t *a, const u512_t *b) {
    uint64_t acc[U512_LIMBS] = {0};
    for (int i = 0; i < U512_LIMBS; ++i) {
        uint64_t carry = 0;
        for (int j = 0; j < U512_LIMBS - i; ++j) {
            uint64_t hi, lo;
            mul64_wide(a->w[i], b->w[j], &hi, &lo);
            uint64_t s1 = acc[i + j] + lo;
            uint64_t c1 = (s1 < acc[i + j]) ? 1ULL : 0ULL;
            uint64_t s2 = s1 + carry;
            uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
            acc[i + j] = s2;
            carry = hi + c1 + c2;
        }
    }
    memcpy(dst->w, acc, sizeof(acc));
}

static unsigned u512_bit_length(const u512_t *a) {
    for (int i = U512_LIMBS - 1; i >= 0; --i) {
        if (a->w[i]) {
            uint64_t v = a->w[i];
            unsigned b = (unsigned)i * 64 + 1;
            while (v >>= 1) ++b;
            return b;
        }
    }
    return 0;
}

static void u512_mod(u512_t *dst, const u512_t *a, const u512_t *mod) {
    u512_t r = *a;
    unsigned r_bits = u512_bit_length(&r);
    unsigned m_bits = u512_bit_length(mod);
    if (m_bits == 0 || r_bits < m_bits) {
        *dst = r;
        return;
    }
    for (int shift = (int)(r_bits - m_bits); shift >= 0; --shift) {
        u512_t m_sh;
        u512_zero(&m_sh);
        unsigned l_sh = (unsigned)shift / 64;
        unsigned b_sh = (unsigned)shift % 64;
        for (int i = 0; i < U512_LIMBS; ++i) {
            unsigned d = (unsigned)i + l_sh;
            if (d < U512_LIMBS) m_sh.w[d] |= mod->w[i] << b_sh;
            if (b_sh && d + 1 < U512_LIMBS) m_sh.w[d + 1] |= mod->w[i] >> (64 - b_sh);
        }
        if (u512_cmp(&r, &m_sh) >= 0) {
            uint64_t borrow = 0;
            for (int i = 0; i < U512_LIMBS; ++i) {
                uint64_t sub = r.w[i] - m_sh.w[i] - borrow;
                borrow = (r.w[i] < m_sh.w[i] || (borrow && r.w[i] == m_sh.w[i])) ? 1ULL : 0ULL;
                r.w[i] = sub;
            }
        }
    }
    *dst = r;
}

static int pylong_to_u512(PyObject *obj, u512_t *out) {
    uint8_t buf[64] = {0};
    PyObject *num = PyNumber_Long(obj);
    if (!num) return -1;

    PyObject *one = PyLong_FromUnsignedLong(1);
    PyObject *shift = PyLong_FromUnsignedLong(512);
    PyObject *two512 = (one && shift) ? PyNumber_Lshift(one, shift) : NULL;
    PyObject *mask = two512 ? PyNumber_Subtract(two512, one) : NULL;
    Py_XDECREF(one);
    Py_XDECREF(shift);
    Py_XDECREF(two512);
    if (!mask) {
        Py_DECREF(num);
        return -1;
    }

    PyObject *masked = PyNumber_And(num, mask);
    Py_DECREF(num);
    Py_DECREF(mask);
    if (!masked) return -1;

    PyObject *to_bytes_fn = PyObject_GetAttrString(masked, "to_bytes");
    Py_DECREF(masked);
    if (!to_bytes_fn) return -1;

    PyObject *args = Py_BuildValue("is", 64, "big");
    PyObject *raw = args ? PyObject_Call(to_bytes_fn, args, NULL) : NULL;
    Py_XDECREF(args);
    Py_DECREF(to_bytes_fn);
    if (!raw) return -1;

    const char *src = PyBytes_AsString(raw);
    Py_ssize_t len = PyBytes_Size(raw);
    if (!src || len != 64) {
        Py_DECREF(raw);
        PyErr_SetString(PyExc_RuntimeError, "failed to serialize u512 bytes");
        return -1;
    }
    memcpy(buf, src, 64);
    Py_DECREF(raw);

    u512_zero(out);
    for (int i = 0; i < U512_LIMBS; ++i) {
        uint64_t v = 0;
        for (int b = 0; b < 8; ++b) {
            v |= ((uint64_t)buf[63 - (i * 8 + b)]) << (b * 8);
        }
        out->w[i] = v;
    }
    return 0;
}

static PyObject *u512_to_pylong(const u512_t *a) {
    uint8_t buf[64];
    for (int i = 0; i < U512_LIMBS; ++i) {
        uint64_t v = a->w[i];
        for (int b = 0; b < 8; ++b) {
            buf[63 - (i * 8 + b)] = (uint8_t)(v & 0xFFU);
            v >>= 8;
        }
    }
    PyObject *raw = PyBytes_FromStringAndSize((const char *)buf, 64);
    if (!raw) return NULL;
    PyObject *cls = (PyObject *)&PyLong_Type;
    PyObject *from_bytes = PyObject_GetAttrString(cls, "from_bytes");
    if (!from_bytes) {
        Py_DECREF(raw);
        return NULL;
    }
    PyObject *args = Py_BuildValue("(Os)", raw, "big");
    Py_DECREF(raw);
    if (!args) {
        Py_DECREF(from_bytes);
        return NULL;
    }
    PyObject *res = PyObject_Call(from_bytes, args, NULL);
    Py_DECREF(args);
    Py_DECREF(from_bytes);
    return res;
}

static PyObject *py_u512_fold(PyObject *self, PyObject *args) {
    (void)self;
    PyObject *h_obj, *salt_obj, *p_obj, *intr_obj, *tran_obj;
    int mode; /* 0 = light, 1 = max */
    if (!PyArg_ParseTuple(args, "OOOOOi", &h_obj, &salt_obj, &p_obj, &intr_obj, &tran_obj, &mode)) {
        return NULL;
    }

    u512_t h, salt, p, m, one, s, out, hh, sh_u, s2, x;
    if (pylong_to_u512(h_obj, &h) < 0 ||
        pylong_to_u512(salt_obj, &salt) < 0 ||
        pylong_to_u512(p_obj, &p) < 0 ||
        pylong_to_u512(intr_obj, &m) < 0) {
        return NULL;
    }

    if (u512_bit_length(&m) == 0) {
        PyErr_SetString(PyExc_ZeroDivisionError, "intr must be non-zero");
        return NULL;
    }

    u512_from_u64(&one, 1);
    unsigned sh = u512_bit_length(&m) >> 1;

    u512_add_wrap(&s, &salt, &one);
    u512_t h1, ps, tmp, shr1;
    u512_add_wrap(&h1, &h, &one);
    u512_add_wrap(&ps, &p, &s);
    u512_mul_trunc(&out, &h1, &ps);
    u512_shr(&shr1, &out, 1);
    u512_xor(&tmp, &out, &shr1);
    u512_xor(&tmp, &tmp, &s);
    u512_mod(&hh, &tmp, &m);
    u512_shr(&sh_u, &hh, sh);
    u512_xor(&hh, &hh, &sh_u);

    u512_xor(&s2, &s, &hh);
    PyObject *hh_py = u512_to_pylong(&hh);
    if (!hh_py) return NULL;
    PyObject *hh_str = PyObject_Str(hh_py);
    Py_DECREF(hh_py);
    if (!hh_str) return NULL;

    PyObject *trans_fn = PyObject_GetAttrString(hh_str, "translate");
    if (!trans_fn) {
        Py_DECREF(hh_str);
        return NULL;
    }
    PyObject *mapped = PyObject_CallOneArg(trans_fn, tran_obj);
    Py_DECREF(trans_fn);
    Py_DECREF(hh_str);
    if (!mapped) return NULL;

    if (pylong_to_u512(mapped, &x) < 0) {
        Py_DECREF(mapped);
        return NULL;
    }
    Py_DECREF(mapped);

    u512_t s2p;
    u512_mul_trunc(&s2p, &s2, &p);
    u512_xor(&x, &x, &s2p);
    u512_mod(&x, &x, &m);

    if (mode != 0) {
        u512_t s3, x1, ps3, out2, shr2;
        u512_add_wrap(&s3, &s2, &one);
        u512_add_wrap(&x1, &x, &one);
        u512_add_wrap(&ps3, &p, &s3);
        u512_mul_trunc(&out2, &x1, &ps3);
        u512_shr(&shr2, &out2, 1);
        u512_xor(&out2, &out2, &shr2);
        u512_xor(&out2, &out2, &s3);
        u512_mod(&out2, &out2, &m);
        u512_shr(&sh_u, &out2, sh);
        u512_xor(&out2, &out2, &sh_u);
        return u512_to_pylong(&out2);
    }

    u512_shr(&sh_u, &x, sh);
    u512_xor(&x, &x, &sh_u);
    u512_mod(&x, &x, &m);
    return u512_to_pylong(&x);
}

static PyObject *py_ks_xor_bytes(PyObject *self, PyObject *args) {
    (void)self;
    Py_buffer data_buf;
    PyObject *ks_iter;
    int decrypt;
    if (!PyArg_ParseTuple(args, "y*Oi", &data_buf, &ks_iter, &decrypt)) {
        return NULL;
    }
    Py_ssize_t n = data_buf.len;
    uint8_t *out = (uint8_t *)PyMem_Malloc((size_t)(n ? n : 1));
    if (!out) {
        PyBuffer_Release(&data_buf);
        return PyErr_NoMemory();
    }
    PyObject *mod_const = PyLong_FromUnsignedLong(256);
    if (!mod_const) {
        PyMem_Free(out);
        PyBuffer_Release(&data_buf);
        return NULL;
    }
    const uint8_t *src = (const uint8_t *)data_buf.buf;
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject *val = PyIter_Next(ks_iter);
        if (!val) {
            Py_DECREF(mod_const);
            PyMem_Free(out);
            PyBuffer_Release(&data_buf);
            if (!PyErr_Occurred()) PyErr_SetString(PyExc_StopIteration, "key_stream exhausted");
            return NULL;
        }
        PyObject *mod256 = PyNumber_Remainder(val, mod_const);
        Py_DECREF(val);
        if (!mod256) {
            Py_DECREF(mod_const);
            PyMem_Free(out);
            PyBuffer_Release(&data_buf);
            return NULL;
        }
        unsigned long ks_byte = PyLong_AsUnsignedLong(mod256);
        Py_DECREF(mod256);
        if (PyErr_Occurred()) {
            Py_DECREF(mod_const);
            PyMem_Free(out);
            PyBuffer_Release(&data_buf);
            return NULL;
        }
        uint8_t k = (uint8_t)(ks_byte & 0xFFU);
        out[i] = decrypt ? (uint8_t)((src[i] - k) & 0xFFU) : (uint8_t)((src[i] + k) & 0xFFU);
    }
    Py_DECREF(mod_const);
    PyObject *res = PyBytes_FromStringAndSize((const char *)out, n);
    PyMem_Free(out);
    PyBuffer_Release(&data_buf);
    return res;
}

static PyMethodDef Methods[] = {
    {"u512_fold", py_u512_fold, METH_VARARGS, "u512 split-width light/max fold"},
    {"ks_apply_bytes", py_ks_xor_bytes, METH_VARARGS, "Apply (pt +/- ks) mod 256 over bytes"},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef moduledef = {
    PyModuleDef_HEAD_INIT,
    "_lecatchu_c",
    "LeCatchu v10 C extension",
    -1,
    Methods
};

PyMODINIT_FUNC PyInit__lecatchu_c(void) {
    return PyModule_Create(&moduledef);
}