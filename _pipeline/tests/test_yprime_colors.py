"""Unit tests for the shared Y' ID colours (yprime_colors.py): the day-0 Y' map, the onion-skin
plots and the per-read structure plot must give every Y' group the same colour.
Run: python _pipeline/tests/test_yprime_colors.py
"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import yprime_colors as yc

LIB = """>Y_Prime_chr12R2,3;chr4R1#Long/Tandem/ID1_Gray
ACGT
>Y_Prime_chr4R2,3,4#Long/Tandem/ID2_Red
ACGT
>Y_Prime_chr14L1#Short/Solo/ID7_Yellow
ACGT
"""
CURATED = """>Y_Prime_chr4R1#Long/Tandem/ID2_Red-Light
ACGT
>Y_Prime_chr4R2#Long/Tandem/ID2_Red-Dark
ACGT
>Y_Prime_chr5R1#Long/Solo/ID3_Blue
ACGT
"""


def _lib(text):
    fh = tempfile.NamedTemporaryFile('w', suffix='.fasta', delete=False)
    fh.write(text); fh.close()
    return fh.name


def test_default_scheme_follows_clustering_names():
    p = yc.YPrimeColors()
    assert p('ID1') == yc.COLOR_HEX['Gray']
    assert p('ID2') == yc.COLOR_HEX['Red']
    assert p('ID7') == yc.COLOR_HEX['Yellow']
    assert p('ID20') == yc.COLOR_HEX['Slate']
    # ID21 wraps back to Gray, which ID1 has: it gets a spare instead
    assert p('ID21') == yc.SPARE[0]
    assert len({p(f'ID{n}') for n in range(1, 31)}) == 30


def test_library_gives_same_colours_as_default_for_pipeline_names():
    p = yc.YPrimeColors(_lib(LIB))
    d = yc.YPrimeColors()
    for n in range(1, 25):
        assert p(f'ID{n}') == d(f'ID{n}'), n


def test_library_name_wins_over_number():
    # a curated library that calls ID3 Blue: ID3 is blue, and ID6 (default Blue) moves to a spare
    p = yc.YPrimeColors(_lib(CURATED))
    assert p('ID3') == yc.COLOR_HEX['Blue']
    assert p('ID6') != yc.COLOR_HEX['Blue']
    assert p('ID2') == yc.COLOR_HEX['Red']          # family level drops the shade


def test_variant_level_keeps_shades_apart():
    p = yc.YPrimeColors(_lib(CURATED), variant=True)
    light, dark = p('ID2_Red-Light'), p('ID2_Red-Dark')
    assert light == yc.shade(yc.COLOR_HEX['Red'], 'Light')
    assert dark == yc.shade(yc.COLOR_HEX['Red'], 'Dark')
    assert light != dark


def test_name_forms_and_non_ids():
    p = yc.YPrimeColors()
    assert p('ID2') == p('2') == p('ID2_Red')
    assert p('chr4R_Y_Prime_3') == yc.NOT_AN_ID
    assert p('?') == yc.NOT_AN_ID


def test_map_and_plots_agree():
    # draw_yprime_map.load_groups (the day-0 map) and YPrimeColors (onion-skin / read plots)
    import draw_yprime_map as dm
    path = _lib(LIB)
    _, colors, _ = dm.load_groups(path, variant=False)
    p = yc.YPrimeColors(path)
    for gid, hexc in colors.items():
        assert p(f'ID{gid}') == hexc, gid


def test_legend_order():
    assert sorted(['ID10', 'ID2', 'chrX', 'ID1'], key=yc.id_sort_key) == ['ID1', 'ID2', 'ID10', 'chrX']


if __name__ == '__main__':
    failed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn(); print(f'PASS {name}')
            except Exception as exc:
                failed += 1; print(f'FAIL {name}: {exc!r}')
    sys.exit(1 if failed else 0)
