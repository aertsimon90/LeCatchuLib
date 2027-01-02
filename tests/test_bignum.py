"""Edge cases for the C arithmetic: compare against Python integers."""
import random
import unittest

import lecatchulib as lib


@unittest.skipUnless(lib.ACCELERATED, "C core not built")
class Arithmetic(unittest.TestCase):
    def test_powm(self):
        rng = random.Random(7)
        for bits in (512, 513, 575, 1024, 2048, 3072, 4096):
            for mod in ((1 << bits) - 1, (1 << (bits - 1)) + 1,
                        rng.getrandbits(bits) | 1 | 1 << (bits - 1)):
                for base, exp in ((0, 0), (0, 5), (1, 0), (2, 1), (mod - 1, 3),
                                  (mod + 5, 65537), (rng.getrandbits(bits), rng.getrandbits(256)),
                                  (2, (1 << 512) - 1)):
                    self.assertEqual(lib._pure.pow(base, exp, mod), pow(base, exp, mod),
                                     (base, exp, mod))

    def test_dh_group(self):
        """Fixed-base table for g=2 and the Legendre shortcut on the real prime."""
        rng = random.Random(9)
        p = lib.LeCatchu_Engine().DH_P
        values = [0, 1, 2, 3, 4, p - 1, p - 2, p + 5, 2**64, 2**1024 - 1]
        values += [rng.randrange(p) for _ in range(40)]
        for x in values:
            self.assertEqual(lib._pure.pow(x, (p - 1) // 2, p), pow(x, (p - 1) // 2, p), x)
        for e in [0, 1, 2, 255, 256, 2**2047, 2**2048 - 1, p - 2] + values:
            self.assertEqual(lib._pure.pow(2, e, p), pow(2, e, p), e)

    def test_fast_fold_ranges(self):
        """Every size around the fixed width limit, against the Python fold."""
        rng = random.Random(10)
        h = lib.LeCustomHash()
        for bits in list(range(4, 90)):
            for mode in ("light", "max"):
                h.ip_onebyte_fold = getattr(h, "_ip_onebyte_fold_" + mode)
                for _ in range(12):
                    m = rng.choice([1 << (bits - 1), (1 << bits) - 1,
                                    1 << (bits - 1) | rng.getrandbits(bits - 1)])
                    h.intr, h.chunk_size = m, max(1, (bits - 1) // 8)
                    h.p = rng.choice([0, m - 1, rng.randrange(m)])
                    h._sh = h.intr.bit_length() >> 1
                    h._p64 = h.p & 0xFFFFFFFFFFFFFFFF
                    data = rng.choice([b"\xff" * 200, b"\x00" * 50, rng.randbytes(rng.randint(1, 300))])
                    self.assertEqual(h.mulbyte(data), self.reference(h, data), (bits, h.p, m))
                    self.assertEqual(h.mulbyte_digest(data, size=40),
                                     self.digest_reference(h, data, 40), (bits, h.p, m))

    def test_hash_with_extreme_parameters(self):
        """Forces rare carry and division branches through hand-set p values."""
        rng = random.Random(8)
        h = lib.LeCustomHash(masksteps=74)
        specials = [0, 1, 2**32 - 1, 2**32, 2**64 - 1, 2**64, 2**127, 2**128 - 1, 2**192 + 1, 2**256 - 1]
        moduli = [10, 2**32 - 1, 2**32 + 1, 2**63, 2**64 - 1, 2**64 + 3,
                  2**95 + 2**32 - 1, 2**128 - 1, 2**160, 2**192 - 2**96, 2**256 - 1]
        for m in moduli:
            for p in specials + [rng.getrandbits(256) for _ in range(10)]:
                h.p, h.intr = p, m
                h.chunk_size = max(1, (h.intr.bit_length() - 1) // 8)
                h._sh = h.intr.bit_length() >> 1
                h._p64 = h.p & 0xFFFFFFFFFFFFFFFF
                data = rng.choice([b"\xff" * 90, b"\x00" * 90, rng.randbytes(90)])
                expected = self.reference(h, data)
                self.assertEqual(h.mulbyte(data), expected, (p, m))

    def digest_reference(self, h, data, size):
        c = self.reference(h, data)
        co, out = c, bytearray()
        for i in range(size):
            c = h.ip_onebyte_fold(c, salt=co + i)
            out.append(c % 256)
        return bytes(out)

    @staticmethod
    def reference(h, data):
        # same steps as mulbyte, using the Python fold
        cs = h.chunk_size
        chunks = [int.from_bytes(b"\x01" + data[i:i + cs], "big") for i in range(0, len(data), cs)]
        c = h.ip_onebyte_fold(chunks[0])
        for x in chunks[1:]:
            c = h.ip_onebyte_fold(x, salt=c) + c
        return h.ip_onebyte_fold(c, salt=c)


if __name__ == "__main__":
    unittest.main()
