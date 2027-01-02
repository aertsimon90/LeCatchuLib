"""Original Python vs installed (C accelerated) package on identical input."""
import importlib.util
import time

import lecatchulib as lib

spec = importlib.util.spec_from_file_location("_reference", lib._pure.__file__)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)


def rate(fn, seconds=0.7):
    n, start = 0, time.perf_counter()
    while True:
        fn()
        n += 1
        t = time.perf_counter() - start
        if t >= seconds:
            return n / t


def cases(mod):
    h = mod.LeCustomHash()
    e = mod.LeCatchu_Engine(h)
    blob = bytes(range(256)) * 16
    pub, priv = e.generate_keypair(seed="s")
    return {
        "mulbyte 32B": lambda: h.mulbyte(blob[:32]),
        "mulbyte_digest 32B": lambda: h.mulbyte_digest(blob[:32]),
        "mulbyte 4KB": lambda: h.mulbyte(blob),
        "raw_encrypt 4KB interval=8": lambda: e.raw_encrypt(blob, b"key", 8),
        "raw_encrypt 4KB interval=1": lambda: e.raw_encrypt(blob, b"key", 1),
        "encrypt_full 1KB": lambda: e.encrypt_full(blob[:1024], b"key"),
        "encrypt_ac 64B": lambda: e.encrypt_ac(blob[:64], pub),
    }


print("C core:", lib.ACCELERATED)
fast, slow = cases(lib), cases(ref)
for name in fast:
    a, b = rate(slow[name]), rate(fast[name])
    print(f"{name:30s} python {a:10.1f}/s   lib {b:10.1f}/s   {b / a:5.1f}x")
