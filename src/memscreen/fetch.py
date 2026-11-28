"""Download the public files of the Bath dataset 1709 and check their SHA-256 sums.

Source: Jafari, M. (2026). Dataset for "From FTIR Spectra to Gas Permeability: Machine Learning for Polymer
Membrane Screening". University of Bath Research Data Archive. https://doi.org/10.15125/BATH-01709 (CC BY 4.0).
"""
from __future__ import annotations

import hashlib
import pathlib
import urllib.request

BASE = "https://researchdata.bath.ac.uk/1709"
SPECTRUM_SUFFIXES = (".jdx", ".dx", ".spa", ".spc", ".sp", ".0")
FILES = {
    # Every file in the deposit (v1, 9 Sep 2026): name: (path on the archive, sha256)
    "Dataset.csv": ("4/Dataset.csv", "df0fc3a5ca477f394291985d3f036c76b29f698d35eabdcc9f495ef8f28a8c2f"),
    "graphs.csv": ("2/graphs.csv", "d1e9d96731c33c3db1a2e485cdfab95bda7a238cd83f4cb30bfbff9f9ae02117"),
    "Gas_Permeability_ML_Pipeline.ipynb": (
        "11/Gas_Permeability_ML_Pipeline.ipynb",
        "e1484922ee7b106dcbf09e48439c05bbf8c54adc0fe1f18b18be8d781a25c2eb",
    ),
    "README.pdf": ("12/README.pdf", "f384d2fca7ed3e129767aa2ceccc9b0c357c005d1fc118b69a7824c9d9d282c3"),
}


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(raw_dir: pathlib.Path, force: bool = False) -> dict[str, str]:
    """Download missing files into raw_dir and verify every checksum. Raises on any mismatch."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    sums = {}
    for name, (rel, expected) in FILES.items():
        dest = raw_dir / name
        if force or not dest.exists():
            tmp = dest.with_suffix(dest.suffix + ".part")
            with urllib.request.urlopen(f"{BASE}/{rel}", timeout=60) as r, open(tmp, "wb") as f:
                f.write(r.read())
            got = sha256(tmp)
            if got != expected:   # keep the good file (if any); never replace it with a bad download
                tmp.unlink()
                raise RuntimeError(f"checksum mismatch for downloaded {name}: expected {expected}, got {got}")
            tmp.replace(dest)
        got = sha256(dest)
        if got != expected:
            raise RuntimeError(f"checksum mismatch for {name}: expected {expected}, got {got}")
        sums[name] = got
    return sums
