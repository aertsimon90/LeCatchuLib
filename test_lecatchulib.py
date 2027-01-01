import time
from lecatchulib import LeCatchu_Engine, LeCustomHash, version


def step(msg):
    print(msg, flush=True)


step(f"[1] version={version}")

h1 = LeCustomHash(masksteps=24, fold_mode="light")
step("[2] LeCustomHash init OK")

t0 = time.perf_counter()
d1 = h1.mulbyte_digest(b"hello lecatchu v10", size=32)
step(f"[3] mulbyte_digest OK in {time.perf_counter() - t0:.3f}s len={len(d1)}")

eng = LeCatchu_Engine(h1)
step("[4] LeCatchu_Engine init OK")

ct = eng.encrypt_full(b"hello!", b"key", interval=8, iv=True, la=True, mac=True)
step(f"[5] encrypt_full OK len={len(ct)}")

pt = eng.decrypt_full(ct, b"key", interval=8, iv=True, la=True, mac=True)
step(f"[6] decrypt_full OK pt={pt!r}")

pub, priv = eng.generate_keypair(seed="node-alpha")
step("[7] generate_keypair OK")

ct_ac = eng.encrypt_ac(b"hello!", pub, interval=8, iv=True, la=True, mac=True)
pt_ac = eng.decrypt_ac(ct_ac, priv, pub=pub, interval=8, iv=True, la=True, mac=True)
step(f"[8] encrypt_ac/decrypt_ac OK pt={pt_ac!r}")