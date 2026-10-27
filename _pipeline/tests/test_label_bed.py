"""Unit tests for the label BED coordinates: label_pretelomeric_regions writes standard 0-based half-open
BED, label_bed.read_label_bed reads current and pre-October-2026 (1-based) files alike, and the library
builders cut exactly the labelled bases.
Run: python _pipeline/tests/test_label_bed.py
"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import label_bed
import label_pretelomeric_regions as lpr
import extract_yprime_fasta as eyf
import make_chopped_spacer_sequences as mcs
import make_x_element_sequences as mxs
from recombination_utils import load_bed_features


def region(chrom, start, end, strand='+'):
    return {'chr': chrom, 'start': start, 'end': end, 'strand': strand, 'bitscore': 1, 'source': '',
            'pident': 99.0, 'query_coverage': 100.0}


# internal regions: 0-based half-open. chr1L: telomere | Y'2 | Y'1 | x_var | x_core | spacer | anchor
REGIONS = {
    'chr1L': {'anchor': [region('chr1', 2000, 2100, '-')], 'x_prime': [region('chr1', 1000, 1500, '-')],
              'y_prime': [region('chr1', 100, 400, '-'), region('chr1', 450, 950, '-')]},
    'chr1R': {'anchor': [region('chr1', 5000, 5100)], 'x_prime': [region('chr1', 5600, 6000)],
              'y_prime': [region('chr1', 6040, 6500)]},
}
SPLIT = {
    'chr1L': {'variable': region('chr1', 1000, 1200, '-'), 'core': region('chr1', 1200, 1500, '-')},
    'chr1R': {'core': region('chr1', 5600, 5800), 'variable': region('chr1', 5800, 6000)},
}


def write_test_bed():
    path = tempfile.NamedTemporaryFile('w', suffix='.bed', delete=False).name
    lpr.write_bed_simplified(REGIONS, path, SPLIT)
    return path


def test_writer_is_zero_based_half_open():
    path = write_test_bed()
    lines = open(path).read().splitlines()
    assert lines[0] == label_bed.HEADER
    rows = {f[3]: (int(f[1]), int(f[2]), int(f[5])) for f in (l.split('\t') for l in lines[1:])}
    os.unlink(path)
    assert rows['chr1L_anchor'] == (2000, 2100, 100)
    assert rows['chr1L_Y_Prime_1'] == (450, 950, 500)          # anchor-proximal copy is number 1
    assert rows['chr1L_Y_Prime_2'] == (100, 400, 300)
    assert rows['chr1L_x_variable_element'] == (1000, 1200, 200)
    assert rows['chr1L_x_core_element'] == (1200, 1500, 300)   # abuts x_variable, no shared base
    assert rows['chr1L_space_between_anchor'] == (1500, 2000, 500)
    assert rows['ITS_chr1L_Y_Prime_1-2'] == (400, 450, 50)
    assert rows['ITS_chr1L_Y_Prime_0-1'] == (950, 1000, 50)
    assert rows['chr1R_space_between_anchor'] == (5100, 5600, 500)
    assert rows['ITS_chr1R_Y_Prime_0-1'] == (6000, 6040, 40)
    for start, end, length in rows.values():
        assert length == end - start


def test_reader_passes_current_files_through():
    path = write_test_bed()
    rows = {r['name']: r for r in label_bed.read_label_bed(path)}
    os.unlink(path)
    assert (rows['chr1L_x_core_element']['start'], rows['chr1L_x_core_element']['end']) == (1200, 1500)
    assert rows['chr1R_Y_Prime_1']['length'] == 460


def test_reader_converts_legacy_one_based_files():
    # the old writer: start + 1 everywhere, except x_core on an L arm and x_variable on an R arm
    # (written unshifted, also when the end has only that part, as 6991 chr5L / chr8L / chr12L do)
    with tempfile.NamedTemporaryFile('w', suffix='.bed', delete=False) as fh:
        fh.write('chr1\t2001\t2100\tchr1L_anchor\t+\t100\n'
                 'chr1\t1001\t1200\tchr1L_x_variable_element\t-\t200\n'
                 'chr1\t1200\t1500\tchr1L_x_core_element\t-\t301\n'
                 'chr1\t1501\t2000\tchr1L_space_between_anchor\t+\t500\n'
                 'chr1\t451\t950\tchr1L_Y_Prime_1\t-\t500\n'
                 'chr1\t5601\t5800\tchr1R_x_core_element\t+\t200\n'
                 'chr1\t5800\t6000\tchr1R_x_variable_element\t+\t201\n'
                 'chr5\t6761\t6872\tchr5L_x_core_element\t-\t112\n')
    assert not label_bed.is_zero_based(fh.name)
    rows = {r['name']: (r['start'], r['end'], r['length']) for r in label_bed.read_label_bed(fh.name)}
    feats = {f['name']: (f['start'], f['end']) for f in load_bed_features(fh.name, 'chr1L')}
    os.unlink(fh.name)
    assert rows['chr1L_anchor'] == (2000, 2100, 100)
    assert rows['chr1L_x_variable_element'] == (1000, 1200, 200)
    assert rows['chr1L_x_core_element'] == (1200, 1500, 300)
    assert rows['chr1L_space_between_anchor'] == (1500, 2000, 500)
    assert rows['chr1L_Y_Prime_1'] == (450, 950, 500)
    assert rows['chr1R_x_core_element'] == (5600, 5800, 200)
    assert rows['chr1R_x_variable_element'] == (5800, 6000, 200)
    assert rows['chr5L_x_core_element'] == (6761, 6872, 111)
    assert feats['chr1L_space_between_anchor'] == (1500, 2000)


def test_libraries_cut_exactly_the_labelled_bases():
    chrom = ''.join('ACGT'[(i * 7 + i // 3) % 4] for i in range(7000))
    genome = {'chr1': chrom}
    assert eyf.extract_sequence(genome, 'chr1', 6040, 6500, '+') == chrom[6040:6500]
    path = write_test_bed()
    spacers = {r['chr_end']: r for r in mcs.parse_bed_for_spacers(path)}
    xs = mxs.parse_bed_for_x_elements(path)
    os.unlink(path)
    s = spacers['chr1R']
    assert chrom[s['start']:s['end']] == chrom[5100:5600]
    assert min(r['start'] for r in xs['chr1L']) == 1000 and max(r['end'] for r in xs['chr1L']) == 1500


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
