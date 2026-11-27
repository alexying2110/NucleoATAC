"""Tests for the kltk-style command line and input handling."""
import os

import pytest

from nucleoatac import main as cli
from nucleoatac.inputs import expand_paths, normalize_genome, valid_bams

DATA = os.path.join(os.path.dirname(__file__), 'data')


def test_no_args_prints_usage_and_fails(capsys):
    assert cli.main([]) == 1
    assert 'commands:' in capsys.readouterr().err


def test_genome_aliases():
    assert normalize_genome('GRCh38') == 'hg38'
    assert normalize_genome('t2t') == 'chm13v2'
    with pytest.raises(ValueError, match='Valid options'):
        normalize_genome('hg42')


def test_directory_and_glob_expansion():
    assert expand_paths([DATA]) == [os.path.join(DATA, 'tiny.bam')]
    assert expand_paths([os.path.join(DATA, '*.bam')]) == [os.path.join(DATA, 'tiny.bam')]


def test_invalid_bams_are_dropped(tmp_path, capsys):
    bad = tmp_path / 'x.bam'
    bad.write_bytes(b'not a bam')
    assert valid_bams([str(bad), str(tmp_path / 'missing.bam')]) == []
    err = capsys.readouterr().err
    assert 'missing index' in err and 'no such file' in err


def test_legacy_run_detection():
    assert cli.is_legacy_run(['--bed', 'a', '--bam', 'b', '--fasta', 'c', '--out', 'd'])
    assert not cli.is_legacy_run(['x.bam', '-p', 'a', '-f', 'c', '-o', 'd'])


def test_run_rejects_unindexed_fasta(tmp_path):
    fa = tmp_path / 'g.fa'
    fa.write_text('>chr1\nACGT\n')
    rc = cli.main(['run', os.path.join(DATA, 'tiny.bam'), '-p', os.path.join(DATA, 'tiny_peaks.bed'),
                   '-f', str(fa), '-o', str(tmp_path / 'out')])
    assert rc == 1
