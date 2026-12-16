"""
Offline PSI-MS controlled vocabulary for pyteomics readers.

Opening an mzML/mzIdentML file with pyteomics calls psims.load_psims(), which
tries to download psi-ms.obo (and uo.obo) from purl.obolibrary.org with no
timeout. On HPC compute nodes without internet this blocks forever.
This module uses the copy bundled with psims, loaded once per process.
"""
from __future__ import annotations

import threading

_CV = None
_LOCK = threading.Lock()

def offline_psims_cv():
    """Return the bundled PSI-MS vocabulary (cached); None if psims is missing."""
    global _CV
    if _CV is None:
        with _LOCK:
            if _CV is None:
                try:
                    from psims.controlled_vocabulary.controlled_vocabulary import (
                        obo_cache, load_psims,
                    )
                except ImportError:
                    return None  # pyteomics raises its own "requires psims" error
                obo_cache.use_remote = False  # covers imported CVs (UO, PATO) too
                _CV = load_psims()
    return _CV
