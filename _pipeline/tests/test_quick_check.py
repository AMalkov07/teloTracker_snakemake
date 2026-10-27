"""Unit tests for the spacer quick check: both strands, reference spacer cut from the contig of that
exact name.
Run: python _pipeline/tests/test_quick_check.py
"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import analyze_features as af


def test_quick_check_both_strands():
    spacer = ''.join('ACGT'[(i * 5 + i // 7) % 4] for i in range(300))
    rc = spacer.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    assert af.spacer_quick_check('TT' + spacer + 'AA', spacer)
    assert af.spacer_quick_check('TT' + rc + 'AA', spacer)          # AC read of an R end, TG read of an L end
    assert not af.spacer_quick_check('TT' + spacer[1:] + 'AA', spacer)
    assert not af.spacer_quick_check(spacer, spacer[:99])           # under 100 bp is never trusted


def test_reference_spacer_contig_matched_by_name():
    # create_ref contigs carry _extended, and a substring test would let chr1 match chr10_extended
    with tempfile.TemporaryDirectory() as d:
        ref = os.path.join(d, 'ref.fasta')
        with open(ref, 'w') as fh:
            fh.write('>chr10_extended\n' + 'G' * 500 + '\n>chr1_extended\n' + 'C' * 100 + 'ACGT' * 50 + 'C' * 100 + '\n')
        feats = [{'feature_type': 'spacer', 'contig': 'chr1', 'start': 100, 'end': 300}]
        assert af.load_reference_spacer(feats, ref) == 'ACGT' * 50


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
