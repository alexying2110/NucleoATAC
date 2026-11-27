"""Input discovery and validation for the command line (kltk conventions).

Primary inputs may be files, globs or directories.  Directories expand to the files
inside them with a valid extension.  Invalid inputs are dropped with a one-line message
on stderr; callers exit 1 when nothing valid is left.
"""

import glob
import os
import sys
from typing import Iterable, List, Optional

import pysam

BAM_EXTENSIONS = ('.bam',)

#: Genome aliases -> canonical name.
GENOME_ALIASES = {
    'hg38': 'hg38', 'grch38': 'hg38',
    'hg19': 'hg19', 'grch37': 'hg19',
    'mm10': 'mm10', 'grcm38': 'mm10',
    'mm39': 'mm39', 'grcm39': 'mm39',
    'mm9': 'mm9', 'ncbim37': 'mm9',
    'chm13': 'chm13v2', 't2t': 'chm13v2', 'chm13v2': 'chm13v2', 'chm13v2.0': 'chm13v2',
    'dm6': 'dm6', 'bdgp6': 'dm6',
    'saccer3': 'sacCer3', 'r64': 'sacCer3',
}

#: Default Tn5 PWM per canonical genome (the package ships Human and Yeast PWMs; the
#: original NucleoATAC used the Human PWM for every non-yeast genome).
GENOME_PWM = {'sacCer3': 'Yeast'}


def warn(msg: str) -> None:
    """One-line message on stderr."""
    sys.stderr.write(msg.rstrip('\n') + '\n')


def normalize_genome(name: Optional[str]) -> Optional[str]:
    """Map a genome alias to its canonical name; raise ValueError listing valid options."""
    if name is None:
        return None
    key = name.lower()
    if key not in GENOME_ALIASES:
        valid = ', '.join(sorted(set(GENOME_ALIASES)))
        raise ValueError(f"unknown genome '{name}'. Valid options: {valid}")
    return GENOME_ALIASES[key]


def expand_paths(items: Iterable[str], extensions=BAM_EXTENSIONS) -> List[str]:
    """Expand files, globs and directories into a sorted, de-duplicated list of files."""
    out: List[str] = []
    for item in items:
        matches = glob.glob(item) if any(c in item for c in '*?[') else [item]
        if not matches:
            warn(f'skipping {item}: no such file')
        for m in matches:
            if os.path.isdir(m):
                out.extend(sorted(os.path.join(m, f) for f in os.listdir(m)
                                  if f.lower().endswith(extensions)))
            else:
                out.append(m)
    seen = set()
    return [p for p in out if not (p in seen or seen.add(p))]


def _has_index(bam: str) -> bool:
    return any(os.path.exists(p) for p in (bam + '.bai', bam + '.csi',
                                           os.path.splitext(bam)[0] + '.bai'))


def bam_problem(bam: str) -> Optional[str]:
    """Return a short reason why ``bam`` cannot be used, or None if it is fine."""
    if not os.path.isfile(bam):
        return 'no such file'
    if not bam.lower().endswith(BAM_EXTENSIONS):
        return 'not a .bam file'
    if not _has_index(bam):
        return 'missing index (.bai/.csi); run `samtools index`'
    try:
        with pysam.AlignmentFile(bam, 'rb') as fh:
            if not fh.references:
                return 'BAM header has no reference sequences'
            # NucleoATAC needs fragments, i.e. paired-end data: look at the first reads.
            for n, read in enumerate(fh.fetch(until_eof=True)):
                if read.is_paired:
                    break
                if n >= 1000:
                    return 'no paired reads in the first 1000 records (paired-end ATAC-seq required)'
    except (ValueError, OSError) as e:
        return f'cannot be read ({e})'
    return None


def valid_bams(items: Iterable[str]) -> List[str]:
    """Expand and validate BAM inputs, dropping invalid ones with a message."""
    good = []
    for bam in expand_paths(items):
        problem = bam_problem(bam)
        if problem:
            warn(f'skipping {bam}: {problem}')
        else:
            good.append(bam)
    return good


def fasta_problem(fasta: str) -> Optional[str]:
    """Return why ``fasta`` cannot be used (missing / not indexed), or None."""
    if not os.path.isfile(fasta):
        return 'no such file'
    if not os.path.exists(fasta + '.fai'):
        return 'missing .fai index; run `samtools faidx`'
    return None


def sample_name(bam: str) -> str:
    """Output prefix for a BAM: its file name without the .bam extension."""
    base = os.path.basename(bam)
    return base[:-4] if base.lower().endswith('.bam') else base
