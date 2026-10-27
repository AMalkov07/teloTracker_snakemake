"""Unit tests for turning RepeatMasker Y' hits into Y' copies (analyze_features.clean_y_prime_hits):
pieces of one copy are merged, fragments shorter than 500 bp dropped, tandem copies kept apart. The
coordinates are reads from the cut99.5 runs.
Run: python _pipeline/tests/test_yprime_copies.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import analyze_features as af

# library entry lengths: long Y' (ID1/ID2 ~6.65 kb, longest 6,872), a short one (5.2 kb)
LEN = {'ID1a': 6650, 'ID2a': 6651, 'ID10a': 6872, 'ID13a': 6650, 'ID12s': 5200, 'ID6a': 6650}


def hit(name, s, e):
    return {'y_prime_name': name, 'match_start': s, 'match_end': e}


def copies(*hits):
    out, merged, dropped = af.clean_y_prime_hits(list(hits), LEN)
    return [(c['y_prime_name'], c['match_start'], c['match_end']) for c in out], merged, dropped


def test_tandem_copies_stay_apart():
    # two whole copies 9 bp apart (the usual tandem spacing)
    assert copies(hit('ID2a', 17663, 24309), hit('ID2a', 24319, 30970)) == \
        ([('ID2a', 17663, 24309), ('ID2a', 24319, 30970)], 0, 0)


def test_one_copy_split_where_it_changes_entry():
    # 7172 IT140 chr12R: ID1 1,861 bp + ID1 4,791 bp, abutting -> one 6,652 bp copy
    assert copies(hit('ID1a', 51742, 53602), hit('ID1a', 53603, 58393)) == ([('ID1a', 51742, 58393)], 1, 0)
    # 7172 IT154 chr14L: an ID13 5' piece + an ID10 3' piece (recombinant Y') -> one copy, larger piece's entry
    assert copies(hit('ID13a', 32994, 34984), hit('ID10a', 34985, 38986)) == ([('ID10a', 32994, 38986)], 1, 0)


def test_overlapping_hits_are_one_copy():
    # 7172 IT140 chr7L: two hits overlapping by 2 kb
    assert copies(hit('ID1a', 33858, 38233), hit('ID6a', 36234, 40457)) == ([('ID1a', 33858, 40457)], 1, 0)


def test_copy_with_a_reversed_stretch():
    # 6991 IT185 chr10L SRR33912129.94611: 817 + 422 (reversed) + 6,169 bp, 7.4 kb in all -> one copy
    assert copies(hit('ID1a', 18906, 19723), hit('ID1a', 19714, 20136), hit('ID1a', 20134, 26303)) == \
        ([('ID1a', 18906, 26303)], 2, 0)


def test_whole_short_copy_keeps_its_neighbour():
    # 6991 day 9 chr5R: a whole short Y' (5,171 of 5,200 bp) then a 1,095 bp piece 27 bp later
    assert copies(hit('ID12s', 7163, 12333), hit('ID6a', 12361, 13455)) == \
        ([('ID12s', 7163, 12333), ('ID6a', 12361, 13455)], 0, 0)


def test_fragments_are_dropped():
    # 6991 day 0 chr5L: a lone 179 bp hit
    assert copies(hit('ID12s', 5801, 5979)) == ([], 0, 1)
    # a whole copy and a 383 bp scrap 9 bp later
    assert copies(hit('ID2a', 216, 6860), hit('ID2a', 6870, 7252)) == ([('ID2a', 216, 6860)], 0, 1)


def test_hits_from_row_round_trip():
    info = {'Y_Prime_chr12R2,3#Long/Tandem/ID2_Red': {'id': 'ID2', 'origin': 'Y_Prime_chr12R2,3'},
            'Y_Prime_chr4R1#Long/Tandem/ID1_Gray': {'id': 'ID1', 'origin': 'Y_Prime_chr4R1'}}
    row = {'y_prime_positions': 'ID2:100-6750;ID1:6760-13400', 'y_prime_entries': 'chr12R2,3|chr4R1'}
    h = af.y_prime_hits_from_row(row, info)
    assert [x['y_prime_name'] for x in h] == ['Y_Prime_chr12R2,3#Long/Tandem/ID2_Red', 'Y_Prime_chr4R1#Long/Tandem/ID1_Gray']
    assert (h[1]['match_start'], h[1]['match_end']) == (6760, 13400)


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
