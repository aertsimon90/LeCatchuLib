"""Build configuration for the optional C core (no external libraries).

LECATCHULIB_PURE=1       build a pure Python (py3-none-any) wheel
LECATCHULIB_REQUIRE_C=1  fail the build if the C core cannot be compiled
"""
import os
import sys

from setuptools import Extension, setup

ext_modules = []
if os.environ.get("LECATCHULIB_PURE") != "1":
    ext_modules.append(
        Extension(
            "lecatchulib._speedups",
            sources=["src/lecatchulib/_speedups.c"],
            depends=["src/lecatchulib/_bignum.h", "src/lecatchulib/_fast.h"],
            extra_compile_args=[] if sys.platform == "win32" else ["-O3"],
            optional=os.environ.get("LECATCHULIB_REQUIRE_C") != "1",
        )
    )

setup(ext_modules=ext_modules)
