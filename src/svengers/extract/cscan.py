"""The compiled per-read loop of the CRAM scan and its helpers (Cython, ``_cscan.pyx``).

The extension is required, not optional: there is no pure-Python fallback, so a scan
never runs a different code path from the one tested. Importing this module fails with
an explicit message when the extension was not built (a checkout used without being
installed) or was built against another pysam than the one imported now (the
extension reads pysam's and htslib's structures directly, their layout is pysam's).
"""

from __future__ import annotations

import pysam

_REBUILD = (
    "rebuild svengers in this environment: `uv sync --reinstall-package svengers`, or "
    "`pip install --no-build-isolation --no-deps --force-reinstall -e .` with Cython, "
    "setuptools and a C compiler installed (README, Installation)"
)

try:
    from . import _cscan
except ImportError as exc:
    raise ImportError(
        "svengers.extract._cscan, the compiled part of the scan, is not built: install "
        "svengers from source with a C compiler (pip install -e . or uv sync); " + _REBUILD
    ) from exc
except ValueError as exc:  # Cython's check of pysam's type sizes at import
    raise ImportError(
        f"svengers.extract._cscan does not match the installed pysam ({exc}); " + _REBUILD
    ) from exc

if _cscan.PYSAM_BUILD_VERSION != pysam.__version__:
    raise ImportError(
        f"svengers.extract._cscan was compiled against pysam {_cscan.PYSAM_BUILD_VERSION}, "
        f"pysam {pysam.__version__} is installed; " + _REBUILD
    )

PYSAM_BUILD_VERSION: str = _cscan.PYSAM_BUILD_VERSION
FLAG_NAMES: tuple[str, ...] = _cscan.FLAG_NAMES
clip_lengths = _cscan.clip_lengths
count_flags = _cscan.count_flags
scan_records = _cscan.scan_records

__all__ = [
    "FLAG_NAMES", "PYSAM_BUILD_VERSION", "clip_lengths", "count_flags", "scan_records",
]
