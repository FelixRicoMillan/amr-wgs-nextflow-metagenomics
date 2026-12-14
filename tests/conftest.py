"""Sustituto de minimap2 basado en mappy (mismo motor) cuando el binario no está instalado."""
import os
import shutil

import pytest

SHIM = """#!/usr/bin/env python3
import sys
import mappy
args = sys.argv[1:]
ref, reads = args[-2], args[-1]
primary_only = "--secondary=no" in args
al = mappy.Aligner(ref, preset="map-ont", best_n=5)
for name, seq, _ in mappy.fastx_read(reads):
    for h in al.map(seq):
        if primary_only and not h.is_primary:
            continue
        print("\\t".join(map(str, [name, len(seq), h.q_st, h.q_en, "+" if h.strand > 0 else "-", h.ctg,
              h.ctg_len, h.r_st, h.r_en, h.mlen, h.blen, h.mapq, "tp:A:" + ("P" if h.is_primary else "S")])))
"""


@pytest.fixture
def minimap2_available(tmp_path, monkeypatch):
    if shutil.which("minimap2"):
        return
    try:
        import mappy  # noqa: F401
    except ImportError:
        pytest.skip("ni minimap2 ni mappy instalados")
    bindir = tmp_path / "bin"
    bindir.mkdir()
    shim = bindir / "minimap2"
    shim.write_text(SHIM)
    shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}:" + os.environ["PATH"])
