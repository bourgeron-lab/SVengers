"""Builds the Cython extensions of svengers; the package metadata is in pyproject.toml.

The extensions cimport pysam (its .pxd files) and include the htslib headers pysam
ships, so the pysam importable here is the one they are compiled against. Its version
is compiled in and checked at import (svengers.extract.cscan): another pysam at runtime
is refused rather than read through a struct layout that may have changed.
"""

import os

import pysam
from Cython.Build import cythonize
from setuptools import Extension, setup

# the directory holding the pysam package: Cython finds pysam/*.pxd there
PYSAM_PXD_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(pysam.__file__)))

extensions = [
    Extension(
        "svengers.extract._cscan",
        ["src/svengers/extract/_cscan.pyx"],
        include_dirs=pysam.get_include(),  # pysam's own headers and htslib's
        define_macros=[("SVENGERS_PYSAM_VERSION", f'"{pysam.__version__}"')],
    ),
]

setup(
    ext_modules=cythonize(
        extensions,
        include_path=[PYSAM_PXD_ROOT],
        compiler_directives={
            "language_level": 3,
            "boundscheck": False,
            "wraparound": False,
            "embedsignature": True,
        },
    ),
)
