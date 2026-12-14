"""Unit tests for the Y' count method (yprime_count_method: probe | library): how run_pipeline.py
finds the library, cutting a library from a label BED, and the count columns y_prime_analysis.py
writes. RepeatMasker itself is not run here.
Run: python _pipeline/tests/test_yprime_count_method.py
"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, '..', 'scripts'), os.path.join(HERE, '..', '..')]
import pandas as pd
import run_pipeline as rp
import count_yprime_copies as cyc
import y_prime_analysis as ya


def raises(fn, *args, **kw):
    try:
        fn(*args, **kw)
    except ValueError as e:
        return str(e)
    return None


def test_probe_is_the_default():
    assert rp.resolve_yprime_library({}, recombination=False) == {'yprime_count_method': 'probe'}
    assert rp.resolve_yprime_library({'yprime_count_method': 'probe', 'strain': '6991_curated'}, True) == \
        {'yprime_count_method': 'probe'}
    assert 'must be probe or library' in raises(rp.resolve_yprime_library, {'yprime_count_method': 'blast'}, False)


def test_library_from_a_fasta_or_a_bed_with_its_genome():
    with tempfile.TemporaryDirectory() as d:
        fa, bed, genome = (os.path.join(d, n) for n in ('y.fasta', 'labels.bed', 'genome.fasta'))
        for p in (fa, bed, genome):
            open(p, 'w').write('>x\nACGT\n')
        assert rp.resolve_yprime_library({'yprime_count_method': 'library', 'yprime_count_library': fa}, False) == \
            {'yprime_count_method': 'library', 'yprime_count_library': fa}
        assert 'yprime_count_genome' in raises(
            rp.resolve_yprime_library, {'yprime_count_method': 'library', 'yprime_count_library': bed}, False)
        assert rp.resolve_yprime_library({'yprime_count_method': 'library', 'yprime_count_library': bed,
                                          'yprime_count_genome': genome}, False) == \
            {'yprime_count_method': 'library', 'yprime_count_bed': bed, 'yprime_count_genome': genome}
        assert 'not found' in raises(rp.resolve_yprime_library, {'yprime_count_method': 'library',
                                                                 'yprime_count_library': fa + '.missing'}, False)


def test_auto_uses_the_day0_labels_in_recombination():
    cfg = {'yprime_count_method': 'library', 'strain': 'AAC', 'base_name': 'AAC_ref'}
    assert rp.resolve_yprime_library(cfg, True) == {
        'yprime_count_method': 'library',
        'yprime_count_library': 'results/AAC_ref/_pipeline/pretelomeric_labels/extracted_yprimes_AAC.fasta'}
    # a day 0 without Y' uses its override library
    assert rp.resolve_yprime_library(dict(cfg, y_prime_lib_override='lib/other.fasta'), True)[
        'yprime_count_library'] == 'lib/other.fasta'
    # the time point's own name does not matter: the day-0 base does
    assert rp.resolve_yprime_library(dict(cfg, base_name='AAC_day3', _day0_base='AAC_ref'), True)[
        'yprime_count_library'].startswith('results/AAC_ref/')


def test_auto_uses_a_shipped_curated_genome_outside_recombination():
    got = rp.resolve_yprime_library({'yprime_count_method': 'library', 'yprime_reference': '6991_curated'}, False)
    assert got == {'yprime_count_method': 'library',
                   'yprime_count_bed': '_pipeline/references/day0/6991_curated/pretelomeric_regions_6991_curated_simp.bed',
                   'yprime_count_genome': '_pipeline/references/day0/6991_curated/6991_curated.fasta'}
    # found by strain too (7172 -> 7172_curated)
    assert rp.resolve_yprime_library({'yprime_count_method': 'library', 'strain': '7172'}, False)[
        'yprime_count_genome'].endswith('7172_curated.fasta')
    # a counts table has no sequence
    assert 'counts table' in raises(rp.resolve_yprime_library,
                                    {'yprime_count_method': 'library', 'yprime_reference': '7021'}, False)
    # nothing to go on
    assert 'no Y\' library found' in raises(rp.resolve_yprime_library,
                                            {'yprime_count_method': 'library', 'strain': 'AAC'}, False)


def test_config_text_records_the_method():
    cfg = {'base_name': 'S1', 'yprime_reference': 'none'}
    text = rp.snakemake_config_text(cfg, recombination=False)
    assert 'yprime_count_method: "probe"' in text and 'yprime_count_library' not in text
    text = rp.snakemake_config_text(dict(cfg, yprime_count_method='library', yprime_reference='6991_curated'), False)
    assert 'yprime_count_method: "library"' in text and 'yprime_count_bed: "_pipeline/references/day0/' in text


def test_library_cut_from_a_label_bed():
    genome = {'chr1': 'AAAACCCCGGGGTTTT', 'chr2': 'ACGTACGTAC'}
    with tempfile.TemporaryDirectory() as d:
        bed = os.path.join(d, 'l.bed')
        open(bed, 'w').write('# header\n'
                             'chr1\t0\t4\tchr1L_anchor\t+\t4\n'
                             'chr1\t4\t8\tchr1L_Y_Prime_1\t+\t4\n'
                             'chr1\t8\t12\tchr1R_Y_Prime_2\t-\t4\n'
                             'chr1\t12\t14\tITS_chr1R_Y_Prime_1-2\t+\t2\n'
                             'chr2\t0\t3\tchr2L_x_core_element\t+\t3\n')
        assert cyc.library_entries(bed, genome) == [('Y_Prime_chr1L1', 'CCCC'), ('Y_Prime_chr1R2', 'CCCC')]
        # a reference without Y' gives an empty library, not an error
        open(bed, 'w').write('chr2\t0\t3\tchr2L_x_core_element\t+\t3\n')
        assert cyc.library_entries(bed, genome) == []


def frame():
    return pd.DataFrame({'read_id': ['a', 'b', 'c'], 'anchor_name': ['chr1L_anchor'] * 3,
                         'y_prime_probe_count': [1.0, 0.0, 2.0], 'chr_end_rank': [0, 0, 0]})


def test_probe_mode_count_is_the_probe():
    df, method = ya.add_count_columns(frame(), 'probe', '', '/nonexistent')
    assert method == 'probe'
    assert list(df['y_prime_count']) == [1.0, 0.0, 2.0] and set(df['y_prime_count_method']) == {'probe'}
    assert 'y_prime_library_count' not in df.columns
    assert list(df.columns)[:5] == ['read_id', 'anchor_name', 'y_prime_probe_count', 'y_prime_count',
                                    'y_prime_count_method']


def test_library_mode_uses_the_library_count():
    with tempfile.TemporaryDirectory() as d:
        lib = os.path.join(d, 'lib.fasta')
        open(lib, 'w').write('>Y_Prime_chr1L1\nACGT\n')
        os.makedirs(os.path.join(d, 'y_prime_library'))
        pd.DataFrame({'read_id': ['a', 'b'], 'y_prime_library_count': [1, 1],
                      'y_prime_library_positions': ['10-6000', '5-6100']}).to_csv(
            os.path.join(d, 'y_prime_library', 'S_chr1L_yprime_copies.tsv'), sep='\t', index=False)
        df, method = ya.add_count_columns(frame(), 'library', lib, os.path.join(d, 'y_prime_library'))
        assert method == 'library'
        assert list(df['y_prime_library_count']) == [1, 1, 0]      # read c: not in any table -> 0
        assert list(df['y_prime_count']) == [1, 1, 0] and list(df['y_prime_probe_count']) == [1.0, 0.0, 2.0]
        assert ya.method_note(df) == " (Y' library copies)"
        # an empty library (reference without Y') falls back to the probe
        open(lib, 'w').write('')
        df, method = ya.add_count_columns(frame(), 'library', lib, os.path.join(d, 'y_prime_library'))
        assert method == 'probe (library empty)' and list(df['y_prime_count']) == [1.0, 0.0, 2.0]
        assert ya.method_note(df) == ''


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
