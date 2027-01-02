"""LeCatchu v10 (LehnCATH5) by aertsimon90.

The public API is the original Python implementation (``_pure``). When the C
extension is available its hot loops replace the Python ones; output and
exceptions stay the same. Set LECATCHULIB_PURE=1 to disable the C core.

Note (10.0.7): The pure core was rewritten with a faster SplitMix-style mixer.
The existing C acceleration targets the previous core and automatically falls
back to pure Python until the C path is updated for the new design.
"""

from . import _pure
from ._pure import LeCatchu_Engine, LeCustomHash, version

__version__ = "10.0.7"
__all__ = ["LeCustomHash", "LeCatchu_Engine", "version", "__version__", "ACCELERATED"]

ACCELERATED = False


def _enable():
    import os

    if os.environ.get("LECATCHULIB_PURE") == "1":
        return False
    try:
        from . import _speedups
    except ImportError:
        return False
    from . import _accel

    _accel.install(_pure, _speedups)
    return True


ACCELERATED = _enable()
