# LeCatchuLib

**10.0.7** — Pure core upgraded to the new LehnCATH5 mixer (SplitMix-style 64-bit path). Public API unchanged. Optional C acceleration falls back to pure Python for this release.

**LeCatchu v10 (LehnCATH5)** by [aertsimon90](https://github.com/aertsimon90), with an optional C core for speed.

This is the packaged library form of the engine. For the main project, documentation, evolution notes, and the pure-Python reference implementation see:

**→ [https://github.com/aertsimon90/LeCatchu](https://github.com/aertsimon90/LeCatchu)**

```bash
pip install LeCatchuLib
```

```python
from lecatchulib import LeCatchu_Engine

engine = LeCatchu_Engine()
packet = engine.encrypt_full(b"hello", b"secret key")
assert engine.decrypt_full(packet, b"secret key") == b"hello"

public, private = engine.generate_keypair()
assert engine.decrypt_ac(engine.encrypt_ac(b"hi", public), private) == b"hi"
```

The public API, outputs and exceptions match the original pure-Python implementation.
`lecatchulib.ACCELERATED` reports whether the C core is active
(`LECATCHULIB_PURE=1` forces the pure path).

The C core is plain C99 with no external libraries. Prebuilt wheels are provided for
Linux (x86_64, i686, aarch64; glibc and musl), macOS (Intel and Apple Silicon), and
Windows (x64, x86, ARM64). Other platforms receive the pure-Python wheel (identical
results, Python speed). To compile the C core on those platforms:

```bash
pip install --no-binary lecatchulib LeCatchuLib
```

**License:** MIT  
**Version:** 10.0.7

LeCatchu is a custom, non-standard design that has not been independently audited.
Use only after reviewing the mechanics, parameters and trade-offs yourself.
