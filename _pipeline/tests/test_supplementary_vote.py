"""Unit tests for the supplementary-alignment vote: a unique placement (MAPQ >= 20) inside a
chromosome end, named by that end (arm resolved).
Run: python _pipeline/tests/test_supplementary_vote.py
"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import analyze_features as af
from label_bed import HEADER


def write_bed(d):
    p = os.path.join(d, 'labels_simp.bed')
    with open(p, 'w') as fh:
        fh.write(HEADER + '\n'
                 'chr11\t20000\t25040\tchr11L_anchor\t+\t5040\n'
                 'chr11\t640000\t645040\tchr11R_anchor\t+\t5040\n'
                 'chr13\t15000\t20040\tchr13L_anchor\t+\t5040\n')
    return p


def test_supplementary_votes_only_unique_placements_inside_an_end():
    with tempfile.TemporaryDirectory() as d:
        regions = af.end_regions(write_bed(d))
    alns = ';'.join(['chr13:1000-9000:60:8000',          # inside chr13L, unique -> votes
                     'chr13:2000-4000:1:2000',           # same end, MAPQ 1 -> ignored
                     'chr11:650000-652000:45:2000',      # chr11R: the read's own chromosome, other arm -> votes
                     'chr11:300000-310000:60:10000',     # interior of chr11 -> not a subtelomeric donor
                     'chr11:1000-3000:60:2000'])         # chr11L = the read's own end -> ignored
    assert af.supplementary_ends(alns, regions, 'chr11L') == ['chr13L', 'chr11R']
    assert af.supplementary_ends('chr9:0-290:1:311', regions, 'chr11L') == []   # telomere repeat, MAPQ 1


def test_load_supplementary_formats():
    with tempfile.TemporaryDirectory() as d:
        bed = write_bed(d)
        new = os.path.join(d, 'new.tsv')
        with open(new, 'w') as fh:
            fh.write('read_id\tsupplementary_contigs\tsupplementary_alignments\n'
                     'r1\tchr13\tchr13:1000-9000:60:8000\nr2\t\t\n')
        assert af.load_supplementary(new, bed, 'chr11L') == {'r1': ['chr13L'], 'r2': []}
        old = os.path.join(d, 'old.tsv')                 # an alignment TSV written before October 2026
        with open(old, 'w') as fh:
            fh.write('read_id\tsupplementary_contigs\nr1\tchr13;chr4\n')
        assert af.load_supplementary(old, bed, 'chr11L') == {'r1': ['chr13', 'chr4']}
        empty = os.path.join(d, 'empty.tsv')             # an end without reads
        open(empty, 'w').write('\n')
        assert af.load_supplementary(empty, bed, 'chr11L') == {}


if __name__ == '__main__':
    failed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn()
                print(f'PASS {name}')
            except Exception as e:  # noqa: BLE001
                failed += 1
                print(f'FAIL {name}: {e!r}')
    sys.exit(1 if failed else 0)
