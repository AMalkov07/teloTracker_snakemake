"""Unit tests for the spacer chunk walk: a full switch needs MIN_SWITCH_CHUNKS (3) chunks naming the
other end; with fewer the spacer gets no call.
Run: python _pipeline/tests/test_spacer_walk.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import analyze_features as af


def chunks(*sources, expected='chr1L'):
    """One 250 bp chunk per source; a non-expected chunk beats the expected end by 8 identity points."""
    out = []
    for i, s in enumerate(sources):
        info = {'source': s, 'pident': 99.0, 'bitscore': 400, 'second_source': '', 'second_pident': 0.0,
                'second_bitscore': 0, 'expected_pident': 99.0 if s == expected else 91.0}
        out.append((i * 250, info))
    return out


def walk(*sources):
    return af.analyze_chunks('r', chunks(*sources), 'chr1L', 'spacer')


def test_one_or_two_chunks_cannot_make_a_full_switch():
    r = walk('chr8R')                                     # 196 of the 339 cut99.5 full switches
    assert (r['spacer_recombination'], r['spacer_source'], r['spacer_plurality_source']) == ('no_data', '', 'chr8R')
    assert walk('chr8R', 'chr1L')['spacer_recombination'] == 'no_data'   # a tie used to pick the first chunk
    # a smear over several ends (6991 IT185 chr12L): the plurality end has two chunks
    assert walk('chr2L', 'chr14R', 'chr9L', 'chr2L', 'chr1L')['spacer_recombination'] == 'no_data'


def test_full_switch_with_three_chunks_still_called():
    r = walk('chr8R', 'chr2L', 'chr8R', 'chr2L', 'chr8R')
    assert (r['spacer_recombination'], r['spacer_source']) == ('full_switch', 'chr8R')


def test_switch_detected_unchanged():
    r = walk('chr1L', 'chr1L', 'chr8R', 'chr8R', 'chr8R')
    assert (r['spacer_recombination'], r['spacer_source'], r['spacer_switch_pos']) == ('switch_detected', 'chr8R', 500)
    assert walk('chr1L', 'chr1L', 'chr1L')['spacer_recombination'] == 'no_change'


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
