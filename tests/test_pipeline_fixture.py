"""End-to-end gate on the tiny fixture (chr22:37.6-37.7 Mb of GSE170245).

Expected outputs were produced by the original NucleoATAC 0.3.4 (py2.7) with only the
uninitialised accumulator fixed (BUGS.md #1).  Tolerances are documented in tests/gate.py.
"""
import os
import subprocess
import sys

DATA = os.path.join(os.path.dirname(__file__), 'data')
GATE = os.path.join(os.path.dirname(__file__), 'gate.py')


def test_pipeline_matches_original(tmp_path):
    out = tmp_path / 'out'
    from nucleoatac.main import main
    rc = main(['run', os.path.join(DATA, 'tiny.bam'), '-p', os.path.join(DATA, 'tiny_peaks.bed'),
               '-f', os.path.join(DATA, 'tiny_genome.fa.gz'), '-o', str(out)])
    assert rc == 0
    assert (out / 'NUCLEOATAC_METADATA.txt').exists()
    res = subprocess.run([sys.executable, GATE, os.path.join(DATA, 'expected'), 'tiny', str(out), 'tiny',
                          '--rtol', '1e-9', '--atol', '1e-12'], capture_output=True, text=True)
    assert res.returncode == 0, res.stdout
