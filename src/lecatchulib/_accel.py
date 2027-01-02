"""Routes the hot methods of ``_pure`` to the C core.

Every fast path first checks that the objects and arguments are exactly what the
C code models. Anything else (subclass overrides, monkeypatches, unusual types,
invalid arguments) runs the original Python method.
"""

import builtins
import sys
from functools import wraps

_MAX_SIZE = 1 << 31
_LIMIT = 1 << 512  # u512 modulus-preserving range for p / intr


def install(pure, c):
    Hash, Engine = pure.LeCustomHash, pure.LeCatchu_Engine
    py_mulbyte = Hash.mulbyte
    py_digest = Hash.mulbyte_digest
    py_digest_block = Hash.mulbyte_digest_block
    py_onebyte = Hash.ip_onebyte
    py_light = Hash._ip_onebyte_fold_light
    py_max = Hash._ip_onebyte_fold_max
    py_key_stream = Engine.key_stream
    py_raw_encrypt = Engine.raw_encrypt
    py_raw_decrypt = Engine.raw_decrypt

    cache = {}

    def config(h):
        """C context for the hash state, or None if C cannot model it."""
        cls = type(h)
        if not isinstance(h, Hash) or cls.ip_onebyte is not py_onebyte:
            return None
        d = h.__dict__
        if "ip_onebyte" in d:
            return None
        fold = d.get("ip_onebyte_fold")
        if getattr(fold, "__self__", None) is not h:
            return None
        func = fold.__func__
        p, m, cs, tran = d.get("p"), d.get("intr"), d.get("chunk_size"), d.get("_tran")
        # fast check: nothing changed since the last call for this object
        e = cache.get(id(h))
        if (e is not None and e[0] is p and e[1] is m and e[2] is cs
                and e[3] is func and e[4] == tran):
            return e[5]
        if func is py_light:
            max_mode = 0
        elif func is py_max:
            max_mode = 1
        else:
            return None
        if not (type(p) is int and type(m) is int and type(cs) is int and type(tran) is dict):
            return None
        if not (0 <= p < _LIMIT and 1 < m < _LIMIT and 1 <= cs <= 63 and len(tran) == 10):
            return None
        table = []
        for code in range(48, 58):
            v = tran.get(code)
            if type(v) is not int or not 48 <= v <= 57:
                return None
            table.append(v - 48)
        handle = c.context(p, m, bytes(table), max_mode, cs)
        if len(cache) >= 64:
            cache.clear()
        cache[id(h)] = (p, m, cs, func, dict(tran), handle)
        return handle

    def is_bytes(data):
        t = type(data)
        if t is bytes or t is bytearray:
            return len(data) > 0
        if t is memoryview:
            try:
                return data.format == "B" and data.ndim == 1 and data.c_contiguous and len(data) > 0
            except ValueError:  # released view
                return False
        return False

    @wraps(py_mulbyte)
    def mulbyte(self, data, fold=True, endfold=True):
        cfg = config(self)
        if cfg is None or not is_bytes(data):
            return py_mulbyte(self, data, fold, endfold)
        return c.mulbyte(cfg, data, bool(fold), bool(endfold))

    def own_mulbyte(h):
        return type(h).mulbyte is mulbyte and "mulbyte" not in h.__dict__

    def digest_wrapper(original, kernel):
        @wraps(original)
        def method(self, data, fold=True, endfold=True, size=32, ff=True):
            cfg = config(self)
            if (cfg is None or not own_mulbyte(self) or not is_bytes(data)
                    or type(size) is not int or not 0 <= size <= _MAX_SIZE):
                return original(self, data, fold, endfold, size, ff)
            return kernel(cfg, data, bool(fold), bool(endfold), size, bool(ff))
        return method

    def crypt_wrapper(original, sign):
        @wraps(original)
        def method(self, bytes_target, key, interval=8):
            h = getattr(self, "hash_engine", None)
            if (type(self).key_stream is py_key_stream
                    and "key_stream" not in self.__dict__
                    and type(interval) is int and 1 <= interval <= sys.maxsize
                    and is_bytes(bytes_target) and is_bytes(key)):
                cfg = config(h)
                if cfg is not None and own_mulbyte(h):
                    width = max(1, (h.intr.bit_length() + 7) // 8)
                    return c.crypt(cfg, bytes_target, key, interval, sign,
                                   bool(self.hash_fold), bool(self.hash_endfold), width)
            return original(self, bytes_target, key, interval)
        return method

    # the engine's 2048 bit group (RFC 3526); prime, so Euler's criterion applies
    prime = Engine(hash_engine=False).DH_P
    half = (prime - 1) // 2

    def fast_pow(base, exp, mod=None):
        # only large Diffie-Hellman style exponentiations are worth sending to C
        if (type(base) is int and type(exp) is int and type(mod) is int
                and base >= 0 and exp >= 0 and mod > 0 and mod & 1
                and 512 <= mod.bit_length() <= 4096 and exp.bit_length() <= 4096):
            size = (mod.bit_length() + 7) // 8
            low = (base % mod).to_bytes(size, "little")
            if mod == prime and exp == half:
                # base^((p-1)/2) is the Legendre symbol: much cheaper to compute
                return c.jacobi(low, mod.to_bytes(size, "little")) % mod
            return c.powm(low, exp.to_bytes((exp.bit_length() + 7) // 8, "little"),
                          mod.to_bytes(size, "little"))
        return builtins.pow(base, exp, mod)

    Hash.mulbyte = mulbyte
    Hash.mulbyte_digest = digest_wrapper(py_digest, c.digest)
    Hash.mulbyte_digest_block = digest_wrapper(py_digest_block, c.digest_block)
    Engine.raw_encrypt = crypt_wrapper(py_raw_encrypt, 1)
    Engine.raw_decrypt = crypt_wrapper(py_raw_decrypt, -1)
    pure.pow = fast_pow
