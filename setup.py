from setuptools import Extension, setup

ext = Extension(
    "lecatchulib._lecatchu_c",
    sources=["src/lecatchulib/_lecatchu_c.c"],
)

setup(ext_modules=[ext])