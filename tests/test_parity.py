from lecatchulib import LeCatchu_Engine, LeCustomHash, version


def test_version_and_hash():
    assert version == 10
    h = LeCustomHash(fold_mode="light")
    d1 = h.mulbyte_digest(b"hello lecatchu v10", size=32)
    d2 = h.mulbyte_digest(b"hello lecatchu v10", size=32)
    assert d1 == d2 and len(d1) == 32


def test_symmetric_roundtrip():
    eng = LeCatchu_Engine()
    key = b"secret-key-v10"
    ct = eng.encrypt_full(b"payload-data", key, interval=8, iv=True, la=True, mac=True)
    pt = eng.decrypt_full(ct, key, interval=8, iv=True, la=True, mac=True)
    assert pt == b"payload-data"


def test_asymmetric_roundtrip():
    eng = LeCatchu_Engine()
    pub, priv = eng.generate_keypair(seed="node-a")
    ct = eng.encrypt_ac(b"asymmetric-v10", pub, iv=True, la=True, mac=True)
    pt = eng.decrypt_ac(ct, priv, pub=pub, iv=True, la=True, mac=True)
    assert pt == b"asymmetric-v10"