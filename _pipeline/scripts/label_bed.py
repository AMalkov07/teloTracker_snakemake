"""Reading the label BED (pretelomeric_regions_<name>_simp.bed) written by label_pretelomeric_regions.py.

The file is standard BED: 0-based, half-open coordinates (a feature covers bases start .. end-1), so a
feature's sequence is `contig_sequence[start:end]` and its length is end - start. Columns: contig, start,
end, name, strand, length. Its first line is HEADER.

Label BEDs written before October 2026 have no HEADER line and 1-based starts (start + 1), except for
one X sub-element per end that the old writer left unshifted: x_core on an L arm and x_variable on an R
arm (the part it took to be second in coordinate order, whether or not the other part existed).
read_label_bed() converts such files, so every caller sees 0-based starts whichever version wrote the file.
"""

HEADER = '# TeloTracker label BED: 0-based half-open coordinates (standard BED); contig start end name strand length'
_MARK = '0-based half-open'
_UNSHIFTED = ('L_x_core_element', 'R_x_variable_element')


def is_zero_based(path):
    """True when the file carries HEADER (written by the current labeller)."""
    with open(path) as fh:
        for line in fh:
            if line.strip():
                return line.startswith('#') and _MARK in line
    return True


def read_label_bed(path):
    """Rows of a label BED as dicts {contig, start, end, name, strand, length}, start 0-based.
    Comment and track lines are skipped; rows with fewer than four columns are ignored."""
    zero_based = is_zero_based(path)
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 4:
                continue
            rows.append({'contig': f[0], 'start': int(f[1]), 'end': int(f[2]), 'name': f[3],
                         'strand': f[4] if len(f) > 4 and f[4] else '+'})
    if not zero_based:
        _from_legacy(rows)
    for r in rows:
        r['length'] = r['end'] - r['start']
    return rows


def _from_legacy(rows):
    """1-based legacy starts -> 0-based, except the X sub-element the old writer left unshifted."""
    for r in rows:
        if not r['name'].endswith(_UNSHIFTED):
            r['start'] -= 1
