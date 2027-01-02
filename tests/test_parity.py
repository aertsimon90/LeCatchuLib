"""The installed package must behave exactly like the untouched Python code."""
import importlib.util
import os
import random
import unittest

import lecatchulib as lib

# A second, never patched copy of the original implementation.
_spec = importlib.util.spec_from_file_location("_reference", lib._pure.__file__)
ref = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ref)

CONFIGS = [
    {}, {"fold_mode": "max"}, {"masksteps": 1}, {"masksteps": 2, "fold_mode": "max"},
    {"masksteps": 10}, {"masksteps": 19}, {"masksteps": 20}, {"masksteps": 38},
    {"masksteps": 39, "fold_mode": "max"}, {"masksteps": 40}, {"masksteps": 74},
    {"masksteps": 74, "fold_mode": "max"}, {"chunkbytes": 1}, {"chunkbytes": 29},
    {"p": b"some key material"}, {"p": -12345}, {"p": 0}, {"p": 1 << 400},
]
ROUNDS = int(os.environ.get("PARITY_ROUNDS", "40"))


def pair(**kw):
    return lib.LeCustomHash(**kw), ref.LeCustomHash(**kw)


def outcome(fn, *a, **kw):
    try:
        return ("ok", fn(*a, **kw))
    except Exception as exc:
        return ("error", type(exc).__name__, str(exc))


class Parity(unittest.TestCase):
    def same(self, a, b, method, *args, **kw):
        self.assertEqual(outcome(getattr(a, method), *args, **kw),
                         outcome(getattr(b, method), *args, **kw),
                         (method, args, kw))

    def test_c_core_present(self):
        if os.environ.get("EXPECT_C") == "1":
            self.assertTrue(lib.ACCELERATED)

    def test_hash(self):
        rng = random.Random(1)
        for cfg in CONFIGS:
            a, b = pair(**cfg)
            self.assertEqual((a.p, a.intr, a.chunk_size, a.masksteps),
                             (b.p, b.intr, b.chunk_size, b.masksteps))
            # fold primitive parity (SplitMix light/max)
            for hval, salt in ((0, 0), (1, 0), (12345, 678), (a.intr - 1, a.p % a.intr)):
                self.assertEqual(a.ip_onebyte_fold(hval, salt), b.ip_onebyte_fold(hval, salt))
                self.assertEqual(a.ip_onebyte(hval, salt), b.ip_onebyte(hval, salt))
            for _ in range(ROUNDS):
                data = rng.randbytes(rng.choice([1, 2, 12, 29, 30, 31, 64, 200]))
                for fold in (True, False):
                    for end in (True, False):
                        self.same(a, b, "mulbyte", data, fold, end)
                size = rng.choice([0, 1, 31, 32, 100])
                ff = rng.random() < 0.5
                fold, end = rng.random() < 0.7, rng.random() < 0.7
                self.same(a, b, "mulbyte_digest", data, fold, end, size, ff)
                self.same(a, b, "mulbyte_digest_block", data, fold, end, size, ff)

    def test_extreme_bytes(self):
        for cfg in CONFIGS:
            a, b = pair(**cfg)
            for data in (b"\x00" * 100, b"\xff" * 100, bytearray(b"abc"), memoryview(b"abcdef")[1:]):
                self.same(a, b, "mulbyte", data)

    def test_raw_cipher(self):
        rng = random.Random(2)
        for cfg in CONFIGS:
            a, b = pair(**cfg)
            ea, eb = lib.LeCatchu_Engine(a), ref.LeCatchu_Engine(b)
            for interval in (1, 2, 3, 8, 1000):
                data = rng.randbytes(rng.choice([1, 7, 64, 300]))
                key = rng.randbytes(rng.choice([1, 16, 44]))
                for fold, end, ff in ((True, True, True), (False, True, True), (True, False, False)):
                    for e in (ea, eb):
                        e.hash_fold, e.hash_endfold, e.hash_ff = fold, end, ff
                    self.same(ea, eb, "raw_encrypt", data, key, interval)
                    self.same(ea, eb, "raw_decrypt", data, key, interval)

    def test_unusual_and_invalid_input(self):
        a, b = pair()
        for data in (b"", None, "text", 5, [1, 2], memoryview(b"abcd").cast("I")):
            self.same(a, b, "mulbyte", data)
        self.same(a, b, "mulbyte_digest", b"x", size=-1)
        self.same(a, b, "mulbyte_digest", b"x", size=1.5)
        ea, eb = lib.LeCatchu_Engine(a), ref.LeCatchu_Engine(b)
        for args in ((b"", b"k"), (b"abc", b""), (b"abc", "k"), ([1, 2, 3], b"k"),
                     (b"abc", b"k", 0), (b"abc", b"k", -8), (b"abc", b"k", 2.0),
                     (b"a", b"k", 0), ("abc", b"k")):
            self.same(ea, eb, "raw_encrypt", *args)

    def test_subclass_override_is_respected(self):
        def build(mod):
            class Custom(mod.LeCustomHash):
                def ip_onebyte(self, h, salt=0):
                    return (h + salt + 7) % self.intr
            return Custom()
        self.same(build(lib), build(ref), "mulbyte_digest", b"hello", fold=False)

    def test_full_protocol(self):
        rng = random.Random(3)
        ea, eb = lib.LeCatchu_Engine(), ref.LeCatchu_Engine()
        key, salt = b"secret key", b"0123456789ab"
        for n in (0, 1, 50, 500):
            data = rng.randbytes(n)
            for interval in (1, 8):
                args = (data, key, interval, salt)
                packet = ea.encrypt_full(*args)
                self.assertEqual(packet, eb.encrypt_full(*args))
                self.assertEqual(eb.decrypt_full(packet, key, interval), data)
                self.assertEqual(ea.decrypt_full(packet, key, interval), data)
                random_layers = ea.encrypt_full(data, key, interval, iv=True, la=True)
                self.assertEqual(eb.decrypt_full(random_layers, key, interval, iv=True, la=True), data)

    def test_asymmetric(self):
        ea, eb = lib.LeCatchu_Engine(), ref.LeCatchu_Engine()
        pub, priv = ea.generate_keypair(seed="seed")
        self.assertEqual((pub, priv), eb.generate_keypair(seed="seed"))
        for sender, receiver in ((ea, eb), (eb, ea)):
            packet = sender.encrypt_ac(b"message", pub)
            self.assertEqual(receiver.decrypt_ac(packet, priv), b"message")
            bad = packet[:-1] + bytes([packet[-1] ^ 1])
            self.assertEqual(outcome(receiver.decrypt_ac, bad, priv),
                             ("error", "ValueError", "decryption failed"))
        self.same(ea, eb, "encrypt_ac", b"x", b"\x00" * 256)
        self.same(ea, eb, "decrypt_ac", b"short", priv)


if __name__ == "__main__":
    unittest.main()
