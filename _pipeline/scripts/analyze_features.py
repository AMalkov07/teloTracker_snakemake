"""
Step 11: Combined feature analysis — recombination detection.

For each read:
  1. Spacer chunk analysis:    250bp chunks BLASTed against combined spacer library
  2. X element whole-region:   read BLASTed against the clustered x-element library;
                               best-hit cluster ID compared to the expected cluster
  3. Y prime analysis:         RepeatMasker against Y prime library, position-by-
                               position ID comparison
  4. Cross-feature reconciliation + confidence scoring

All analyses run on EVERY read — no gating by alignment classification or Y prime status.

Usage:
  python analyze_features.py \
      --reads-fasta       <per-chr-end reads FASTA> \
      --alignment-tsv     <step 10 supplementary alignment TSV> \
      --day0-bed          <day0 BED features file> \
      --y-prime-lib       references/extracted_yprimes_{strain}.fasta \
      --spacer-lib-dir    references/pairings_for_spacers/{strain}_pairings/ \
      --x-element-lib     references/clustered_x_elements_{strain}.fasta \
      --chr-end           chr4R  --strain 7302 \
      --output-tsv        results/{base}/recombination/{base}_{chr_end}_features.tsv \
      --threads           4
"""

import argparse
import os
import re
import sys
import tempfile

# Ensure scripts/ is on the import path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd

import yprime_path as ypath

from label_bed import read_label_bed
from recombination_utils import (
    load_bed_features,
    telo_side_from_header,
    run_blast,
    write_results_tsv,
    BLAST_MIN_PIDENT,
    SPACER_CHUNK_SIZE,
)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

CHUNK_SIZE = SPACER_CHUNK_SIZE  # 250bp, non-overlapping

# Feature distinctiveness weights (Factor 1 of confidence scoring)
DISTINCTIVENESS = {
    'spacer': 0.9,      # spacers are generally unique between chr ends
    'y_prime': 0.6,     # distinct between IDs but ID assignment can be unreliable
    'x_element': 0.4,   # often similar across chr ends
}

# Confidence penalties
COMPLEXITY_PENALTY = 0.3       # multiplied when cross-feature results are inconsistent
PARTIAL_AGREEMENT_FACTOR = 0.7 # when features partially agree

# Minimum percent-identity advantage a chunk's best non-expected hit must have
# over its best-to-expected hit before the chunk is counted as "switched".
# Prevents duplicated / near-duplicated regions (where best-hit BLAST ties
# between chr_ends) from spuriously flipping chunks to a different source and
# tripping the consecutive-chunk switch detector. Larger than the ~1-3% ONT
# read error rate, smaller than the gap you'd see at a real recombination
# breakpoint (typically 5-10%+).
MIN_SWITCH_GAP_PCT = 3.0

# Chunks a spacer switch needs: a switch_detected run of this many consecutive chunks from the new
# end, and a full_switch at least this many chunks naming the other end (with fewer the spacer gets
# no call, 'no_data').
MIN_SWITCH_CHUNKS = 3

# X-element switch rules (whole-region BLAST, one best hit per read).
# A switch needs the best hit to cover at least X_MIN_SWITCH_COVERAGE of the
# library X it matched: reads that keep only 50-100 bp of X before the telomere
# otherwise match some other end at 80-92 % and are called a full switch
# (~a third of 6991 TeloTag's day-0 "recombinants"). Too short -> no_data.
# It must also beat the read's hit to its own end's X by X_MIN_SWITCH_GAP_PCT
# identity points; a near-tie is no_change. Smaller than the spacer gap because
# X is one alignment of ~700 bp, not a run of chunks.
X_MIN_SWITCH_COVERAGE = 0.5
X_MIN_SWITCH_GAP_PCT = 1.0

# Axis state when the end being analysed has no entry in that axis' day-0 library (no X /
# spacer labelled for it on the day-0 reference, or no library at all). Without its own
# entry a read can only ever "differ", so no spacer / X call is made for that end.
AXIS_NOT_IN_LIBRARY = 'not_in_library'

# ---------------------------------------------------------------------------
# Attribution mode (see docs/attribution_v2.md)
#   legacy : the pre-2026-09 behaviour -- source voted by spacer / x-element /
#            supplementary only; the Y' array never votes; only the first Y'
#            ID is compared against the reference ends.
#   v2     : the full gained Y' array is matched against every reference end
#            (contiguous / rotated / periodic), a unique match votes for the
#            donor, arm-less supplementary hits can no longer out-vote an
#            arm-resolved source, spacer source = post-breakpoint segment,
#            deterministic tie-break, mechanism tag, Loss confirmation.
# ---------------------------------------------------------------------------
ATTRIBUTION_MODE = 'v2'

VOTE_WEIGHTS = {
    'spacer': 1.0,
    'y_prime_fingerprint_3': 1.0,   # unique donor, gained segment >= 3 Y'
    'y_prime_fingerprint_2': 0.6,   # unique donor, gained segment == 2 Y'
    'y_prime_fingerprint_1': 0.5,   # a single Y' whose variant exists at exactly one end
    'y_prime_candidates': 0.3,      # 2-3 candidate donors: spread, never wins alone
    'x_element': 0.5,
    'supplementary': 0.4,
    'supplementary_armless': 0.25,
}
AXIS_PRIORITY = ['spacer', 'y_prime', 'x_element', 'supplementary']   # tie-break order
STRUCTURAL_MIN_CONF = 0.2       # a spacer/x switch below this cannot name the proximal donor on its own
LOSS_UNCONFIRMED_FACTOR = 0.5
TELO_CONFIRMED_MIN_REPEAT = 30      # same "qualifying" definition as read_summary.tsv
# A read's end is also confirmed when enough reads agree on it (see concordant_end_confirmation).
# Measured on 7372 (days 0 and 3): reads with the same array at the same end start their
# telomere within 8 bp of the group median (median), 40 bp at the 90th percentile.
CONCORDANT_WINDOW = 50              # bp between telomere starts
CONCORDANT_MIN_READS = 3            # the read itself plus two others
CONCORDANT_DOMINANT_RATIO = 10      # see concordant_end_confirmation: the spacer-break guard


# ---------------------------------------------------------------------------
# Confidence, v3: two separate questions, two scores
# ---------------------------------------------------------------------------
# overall_confidence answered two different questions with one number and was dominated by
# hardcoded values: every non-recombinant read got 0.95, and 59 % of recombinant reads sat on
# a 0.30 / 0.33 floor (verification/reports/confidence_audit). It is kept, deprecated, and
# replaced by:
#
#   recombination_confidence  is this read's CALL right -- did its subtelomere really change
#                             (or, for an unchanged read, is it really unchanged)?
#   donor_confidence          is the NAMED DONOR right? Recombinant reads only; 0 when the
#                             donor is 'ambiguous'.
#
# Each score is built only from evidence recorded on the read, and each read carries the
# components in confidence_basis so a value can always be explained.

# Strength of one kind of evidence that the read CHANGED, in [0, 1]. Combined across kinds
# as a noisy-OR (1 - prod(1 - s)), so independent evidence accumulates.
CHANGE_EVIDENCE = {
    'y_gain_per_copy': 0.5,      # each extra Y' copy halves the chance the gain is spurious
    'y_unconfirmed_end': 0.8,    # multiplier when the read does not reach the telomere
    'y_id_change': 0.5,          # an ID mismatch can be two near-identical Y' IDs confused
    'y_id_change_mixed': 0.7,    # multiplier when the array after the change is not uniform
    'y_loss_confirmed': 0.8,     # fewer copies, and the read demonstrably reaches the telomere
    'y_loss_unconfirmed': 0.4,   # fewer copies, but the read may simply end early
}
# Confidence that an UNCHANGED read is really unchanged.
NO_CHANGE_CONFIRMED = 0.95       # read reaches the telomere: nothing downstream is unseen
NO_CHANGE_UNCONFIRMED = 0.7      # read stops early: a change beyond its end cannot be ruled out

# Strength of evidence FOR a particular donor end, per axis, in [0, 1].
DONOR_EVIDENCE = {
    'x_element_scale': 0.6,      # X-element clusters are only ~76-88 % distinct between ends
}
DONOR_DISSENT_PENALTY = 0.5      # x (1 - 0.5 * strongest evidence for a DIFFERENT end)


def _noisy_or(strengths):
    p = 1.0
    for s in strengths:
        p *= 1.0 - max(0.0, min(1.0, float(s)))
    return 1.0 - p


def spacer_switch_strength(spacer_conf):
    """spacer_confidence is 0.9 * min(1, identity gap / 10); undo the fixed 0.9 factor so the
    strength is the gap itself, on [0, 1]."""
    return max(0.0, min(1.0, float(spacer_conf or 0) / DISTINCTIVENESS['spacer']))


def y_change_strength(status, n_gained, downstream_consistent, telo_confirmed):
    """Evidence that the Y' array really differs from the day-0 end, from what kind of
    difference it is. telo_confirmed is True / False, or None when unknown."""
    unconfirmed = telo_confirmed is False
    if status == "Y' Gain":
        s = 1.0 - CHANGE_EVIDENCE['y_gain_per_copy'] ** max(1, int(n_gained or 1))
        return s * (CHANGE_EVIDENCE['y_unconfirmed_end'] if unconfirmed else 1.0)
    if status in ("1st Y' Change", "Y' Recombination"):
        s = CHANGE_EVIDENCE['y_id_change']
        if not downstream_consistent:
            s *= CHANGE_EVIDENCE['y_id_change_mixed']
        return s * (CHANGE_EVIDENCE['y_unconfirmed_end'] if unconfirmed else 1.0)
    if status == "Y' Loss":
        return CHANGE_EVIDENCE['y_loss_unconfirmed' if unconfirmed else 'y_loss_confirmed']
    return 0.0


def recombination_confidence(recombinant, spacer_switch, spacer_conf, x_switch, x_conf,
                             y_status, n_gained, downstream_consistent, telo_confirmed):
    """Confidence in the read's call. Returns (score, basis string)."""
    if not recombinant:
        if telo_confirmed is False:
            return NO_CHANGE_UNCONFIRMED, 'no_change;end_unconfirmed'
        return NO_CHANGE_CONFIRMED, 'no_change;end_confirmed' if telo_confirmed else 'no_change'
    parts, strengths = [], []
    if spacer_switch:
        s = spacer_switch_strength(spacer_conf); strengths.append(s); parts.append(f'spacer={s:.2f}')
    if x_switch:
        s = max(0.0, min(1.0, float(x_conf or 0))); strengths.append(s); parts.append(f'x={s:.2f}')
    ys = y_change_strength(y_status, n_gained, downstream_consistent, telo_confirmed)
    if ys:
        strengths.append(ys); parts.append(f'yprime={ys:.2f}')
    return round(_noisy_or(strengths), 4), ';'.join(parts)


def donor_confidence(best_source, pool, axis_evidence):
    """Confidence that best_source is the right donor.

    pool           {end: vote weight} the source was chosen from
    axis_evidence  [(axis, end, strength)] -- every axis that pointed at SOME end, with the
                   strength of that evidence; axes for best_source support it, axes for any
                   other end dissent.
    Returns (score, basis string)."""
    if not best_source or best_source == 'ambiguous':
        return 0.0, 'no_donor'
    support = [s for a, e, s in axis_evidence if _same_end(e, best_source)]
    dissent = [s for a, e, s in axis_evidence if not _same_end(e, best_source)]
    strength = _noisy_or(support)
    ranked = sorted(pool.values(), reverse=True) if pool else []
    if len(ranked) >= 2 and ranked[0] > 0:
        margin = (ranked[0] - ranked[1]) / ranked[0]
    else:
        margin = 1.0
    score = strength * (0.5 + 0.5 * margin)
    if dissent:
        score *= 1.0 - DONOR_DISSENT_PENALTY * max(dissent)
    basis = (f'support={strength:.2f};margin={margin:.2f}'
             + (f';dissent={max(dissent):.2f}' if dissent else ''))
    return round(score, 4), basis


def _no_change_confidence(telo_confirmed):
    rc, basis = recombination_confidence(False, False, 0, False, 0, 'No Change', 0, True, telo_confirmed)
    return {'recombination_confidence': rc, 'donor_confidence': '',
            'confidence_basis': f'call[{basis}] donor[n/a]'}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description='Combined feature analysis — chunk-based')
    p.add_argument('--reads-fasta',    default='')
    p.add_argument('--alignment-tsv',  default='', help='Step 10 supplementary alignment TSV')
    p.add_argument('--anchor-tsv',     default='', help='Per-chr-end anchor BLAST TSV with match_start/end_on_read')
    p.add_argument('--day0-bed',       required=True)
    p.add_argument('--day0-ref',       default='', help='Day0 reference FASTA (for spacer quick check)')
    p.add_argument('--y-prime-lib',    required=True)
    p.add_argument('--spacer-lib-dir',     default='', help='Directory with spacer pairing FASTAs')
    p.add_argument('--x-element-lib',      default='', help='Clustered x-element library FASTA (one entry per cluster)')
    p.add_argument('--chr-end',        required=True)
    p.add_argument('--strain',         default='')
    p.add_argument('--output-tsv',     required=True)
    p.add_argument('--threads',        type=int, default=4)
    p.add_argument('--min-reads-per-chr-end', type=int, default=3,
                   help='Minimum reads required for meaningful per-chr-end '
                        'recombination analysis. If fewer reads survive telomere '
                        'filtering for this chr_end, the script aborts with a '
                        'coverage diagnostic instead of emitting near-empty output. '
                        'Default: 3. Set to 0 to force-run on any input.')
    p.add_argument('--attribution-mode', choices=['legacy', 'v2'], default='v2',
                   help='Source-attribution logic (default v2; legacy reproduces the pre-v2 calls)')
    p.add_argument('--telo-tsv',  default='', help='<base>_post_telo_trimming.tsv (telomere-end confirmation)')
    p.add_argument('--probe-tsv', default='', help="<base>_post_y_prime_probe.tsv (Y' probe counts)")
    p.add_argument('--strict-lib', dest='strict_lib', action='store_true', default=None,
                   help="Abort if any reference Y' in the BED cannot be resolved in the Y' library (default on in v2)")
    p.add_argument('--no-strict-lib', dest='strict_lib', action='store_false')
    p.add_argument('--y-prime-id-level', choices=['family', 'variant'], default='family',
                   help="Y' ID granularity taken from the library headers (variant = keep the colour shade)")
    p.add_argument('--reprocess-tsv', default='',
                   help='Re-run the Y\'-array comparison and reconciliation on an existing '
                        '*_features.tsv (no BLAST / RepeatMasker). Spacer / x-element results are '
                        'taken from the TSV as they are.')
    args = p.parse_args()
    if not args.reprocess_tsv:
        for name in ('reads_fasta', 'alignment_tsv', 'spacer_lib_dir', 'x_element_lib'):
            if not getattr(args, name):
                p.error(f'--{name.replace("_", "-")} is required unless --reprocess-tsv is given')
    if args.strict_lib is None:
        args.strict_lib = (args.attribution_mode == 'v2')
    return args


def print_coverage_diagnostic(chr_end, n_reads, threshold, reads_fasta):
    """Emit a human-readable note to stderr when coverage is below threshold."""
    # reads_fasta is e.g. results/<base>/_pipeline/telomere_filtered_reads/<base>_<chr_end>_telomere_reads.fasta
    pipeline_dir = os.path.dirname(os.path.dirname(reads_fasta))
    base_dir     = os.path.dirname(pipeline_dir)
    base_name    = os.path.basename(base_dir) or '<base_name>'

    bar = '-' * 72
    lines = [
        '',
        bar,
        f'SKIPPING chr_end={chr_end}: insufficient coverage '
        f'({n_reads} read(s) available, {threshold} required)',
        bar,
        '  Writing an empty features.tsv and a .skipped sidecar so the final',
        '  recombination_summary.tsv will mark this chr_end as "skipped"',
        '  instead of conflating it with chr_ends that ran but found no events.',
        '  The pipeline will continue with the other chr_ends.',
        '',
        '  For upstream diagnosis of why this chr_end is under-covered:',
        f'    Reads that reached this step (possibly empty):',
        f'      {reads_fasta}',
        f'    Adapter-trimming log (look for over-aggressive trimming):',
        f'      {pipeline_dir}/porechop/{base_name}_porechop.log',
        f'    Per-read telomere-repeat stats:',
        f'      {pipeline_dir}/{base_name}_post_telo_trimming.tsv',
        '',
        '  Common causes:',
        '    - Low telomeric read coverage for this chromosome end in the raw',
        '      sequencing data (biological / experimental).',
        '    - Reads too short after length filtering (filter_reads.py min-length).',
        '    - Wrong anchor_set for this strain (chr-end anchor FASTA does not',
        '      match the reads in samples_dorado_basecalled/).',
        '    - Over-aggressive adapter trimming in porechop_abi.',
        '',
        '  To force-run undercovered chr_ends, pass --min-reads-per-chr-end 0',
        '  to analyze_features.py (not recommended for science).',
        bar,
        '',
    ]
    print('\n'.join(lines), file=sys.stderr)


def write_skipped_sidecar(output_tsv_path, chr_end, n_reads, threshold):
    """Write <output_tsv>.skipped to signal the aggregator that this chr_end was
    skipped due to low coverage (vs ran-but-found-no-events)."""
    sidecar_path = output_tsv_path + '.skipped'
    reason = f'insufficient_coverage: {n_reads} read(s) available, threshold is {threshold}'
    with open(sidecar_path, 'w') as fh:
        fh.write(reason + '\n')

# ---------------------------------------------------------------------------
# FASTA loading
# ---------------------------------------------------------------------------

def load_reads(fasta_path):
    """Return (dict {read_id: sequence}, dict {read_id: full_header})."""
    seqs, headers = {}, {}
    cur_id, cur_seq = None, []
    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if cur_id is not None:
                    seqs[cur_id] = ''.join(cur_seq)
                hdr = line[1:]
                cur_id = hdr.split()[0]
                headers[cur_id] = hdr
                cur_seq = []
            else:
                cur_seq.append(line)
    if cur_id is not None:
        seqs[cur_id] = ''.join(cur_seq)
    return seqs, headers

# ---------------------------------------------------------------------------
# Chunking + batch BLAST
# ---------------------------------------------------------------------------

def build_combined_library(lib_dir, tmp_dir, label):
    """Concatenate all FASTA files in a directory into one deduplicated combined library.
    Removes duplicate sequences (same header) that appear across multiple pairing files."""
    if not os.path.isdir(lib_dir):
        return None
    combined_path = os.path.join(tmp_dir, f'{label}_combined.fasta')
    seen_headers = set()
    with open(combined_path, 'w') as out:
        for fname in sorted(os.listdir(lib_dir)):
            if not fname.endswith('.fasta'):
                continue
            fpath = os.path.join(lib_dir, fname)
            writing = False
            with open(fpath) as inp:
                for line in inp:
                    if line.startswith('>'):
                        header = line.strip()
                        if header in seen_headers:
                            writing = False
                        else:
                            seen_headers.add(header)
                            writing = True
                            out.write(line)
                    elif writing:
                        out.write(line)
    if os.path.getsize(combined_path) == 0:
        return None
    print(f'  {label} combined library: {len(seen_headers)} unique sequences (deduplicated)')
    return combined_path


def chunk_reads(read_seqs, chunk_size=CHUNK_SIZE):
    """Chunk all reads into non-overlapping pieces.
    Returns list of (chunk_id, sequence) where chunk_id = '{read_id}__chunk_{i}'."""
    chunks = []
    for read_id, seq in read_seqs.items():
        for i in range(0, len(seq), chunk_size):
            chunk_seq = seq[i:i + chunk_size]
            if len(chunk_seq) >= chunk_size // 2:  # keep chunks at least half-size
                chunk_id = f'{read_id}__chunk_{i}'
                chunks.append((chunk_id, chunk_seq))
    return chunks


BLAST_BATCH_SIZE = 2000  # max chunks per BLAST call to avoid OOM

def batch_blast_chunks(chunks, library_fasta, tmp_dir, label):
    """Write chunks to temp FASTA, BLAST against library in batches, return DataFrame."""
    if not chunks or not os.path.exists(library_fasta) or os.path.getsize(library_fasta) == 0:
        return pd.DataFrame(columns=['qseqid', 'sseqid', 'pident', 'bitscore', 'length'])

    all_dfs = []
    for batch_idx in range(0, len(chunks), BLAST_BATCH_SIZE):
        batch = chunks[batch_idx:batch_idx + BLAST_BATCH_SIZE]
        batch_label = f'{label}_batch{batch_idx}'
        chunk_fasta = os.path.join(tmp_dir, f'{batch_label}_chunks.fasta')
        with open(chunk_fasta, 'w') as fh:
            for chunk_id, seq in batch:
                fh.write(f'>{chunk_id}\n{seq}\n')

        df = run_blast(chunk_fasta, library_fasta, tmp_dir, label=batch_label)
        if not df.empty:
            all_dfs.append(df)

    if all_dfs:
        return pd.concat(all_dfs, ignore_index=True)
    return pd.DataFrame(columns=['qseqid', 'sseqid', 'pident', 'bitscore', 'length'])


def parse_chunk_results(blast_df, expected_chr_end=None):
    """Parse batch BLAST results into per-read, per-chunk best hits.

    Returns dict: {read_id: [(chunk_start, info_dict), ...]} sorted by chunk_start.

    When expected_chr_end is provided, info also carries 'expected_pident' — the
    highest pident of any hit to the expected chr_end for that chunk. The
    analyze_chunks() gap rule uses this to decide whether a chunk's best hit to
    a different chr_end is enough of a signal to count as a "switched" chunk.
    """
    if blast_df.empty:
        return {}

    # First pass: collect best hit per (read, chunk) + track best pident seen
    # for the expected chr_end separately.
    best_hits = {}
    second_hits = {}
    best_expected_pident = {}  # (read, chunk) -> best pident with source==expected
    for _, row in blast_df.iterrows():
        qid = row['qseqid']
        parts = qid.rsplit('__chunk_', 1)
        if len(parts) != 2:
            continue
        read_id = parts[0]
        chunk_start = int(parts[1])
        source = _subject_to_chr_end(row['sseqid'])
        key = (read_id, chunk_start)

        if expected_chr_end and source == expected_chr_end:
            prev = best_expected_pident.get(key, -1.0)
            if row['pident'] > prev:
                best_expected_pident[key] = row['pident']

        if key not in best_hits or row['bitscore'] > best_hits[key]['bitscore']:
            # Demote current best to second
            if key in best_hits and best_hits[key]['source'] != source:
                second_hits[key] = best_hits[key]
            best_hits[key] = {
                'source': source,
                'pident': row['pident'],
                'bitscore': row['bitscore'],
            }
        elif key not in second_hits or row['bitscore'] > second_hits[key]['bitscore']:
            if source != best_hits[key]['source']:
                second_hits[key] = {
                    'source': source,
                    'pident': row['pident'],
                    'bitscore': row['bitscore'],
                }

    # Merge best + second + expected into final structure
    results = {}
    for (read_id, chunk_start), info in best_hits.items():
        sec = second_hits.get((read_id, chunk_start), {})
        info['second_source'] = sec.get('source', '')
        info['second_pident'] = sec.get('pident', 0.0)
        info['second_bitscore'] = sec.get('bitscore', 0)
        info['expected_pident'] = best_expected_pident.get((read_id, chunk_start), 0.0)
        results.setdefault(read_id, []).append((chunk_start, info))

    # Sort by chunk_start
    for read_id in results:
        results[read_id].sort(key=lambda x: x[0])

    return results


def _subject_to_chr_end(sseqid):
    """Extract chr end from BLAST subject ID."""
    m = re.search(r'(chr\d+[LR])', sseqid)
    return m.group(1) if m else sseqid

# ---------------------------------------------------------------------------
# Spacer quick check (exact substring match)
# ---------------------------------------------------------------------------

_COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def load_reference_spacer(bed_features, day0_ref_fasta):
    """The reference spacer of this chr end (its label BED interval, 0-based half-open) as the
    day-0 reference reads it on the + strand, or '' when there is none. The contig is matched by
    name: the label BED strips the '_extended' suffix create_ref contigs carry, and a substring
    test would let 'chr1' match 'chr10_extended'."""
    spacer_feats = [f for f in bed_features if f['feature_type'] == 'spacer']
    if not spacer_feats:
        return ''
    # Use the first (should be only) spacer feature
    spacer = spacer_feats[0]
    try:
        from recombination_utils import read_fasta
        ref_seqs = read_fasta(day0_ref_fasta)
        contig = spacer['contig']
        for header, seq in ref_seqs.items():
            if header.split()[0] in (contig, contig + '_extended'):
                return seq[spacer['start']:spacer['end']].upper()
    except Exception:
        pass
    return ''


def spacer_quick_check(read_seq, reference_spacer):
    """True when the whole reference spacer occurs in the read exactly (100 % identity, full
    length), on either strand: the per-end FASTA holds TG reads (anchor -> telomere) and AC reads
    (telomere -> anchor), so half of them carry the spacer reverse-complemented."""
    if not reference_spacer or len(reference_spacer) < 100:
        return False
    read_seq = read_seq.upper()
    return reference_spacer in read_seq or reference_spacer.translate(_COMPLEMENT)[::-1] in read_seq


# ---------------------------------------------------------------------------
# Spacer / X element analysis (chunk walk)
# ---------------------------------------------------------------------------

def spacer_interval(telo_side, read_len, anchor_start, anchor_end, x_start, x_end, yp_start, yp_end):
    """Read coordinates of the spacer: anchor -> first of (x element, Y' array).
    Falls back to the read boundary when a feature is unknown (-1)."""
    if telo_side == 'end':
        sp_start = anchor_end if anchor_end >= 0 else 0
        sp_end = x_start if x_start >= 0 else (yp_start if yp_start >= 0 else read_len)
    else:
        sp_start = x_end if x_end >= 0 else (yp_end if yp_end >= 0 else 0)
        sp_end = anchor_start if anchor_start >= 0 else read_len
    return sp_start, sp_end


def chunks_in_interval(chunk_hits, start, end, chunk_size=CHUNK_SIZE):
    """Keep the chunks whose midpoint lies inside [start, end)."""
    return [(pos, info) for pos, info in chunk_hits if start <= pos + chunk_size // 2 < end]


def analyze_chunks(read_id, chunk_hits, expected_chr_end, feature_name):
    """Walk chunks for one read, detect source switches.

    Returns dict with analysis results.
    """
    if not chunk_hits:
        return {
            f'{feature_name}_start': -1,
            f'{feature_name}_end': -1,
            f'{feature_name}_size': 0,
            f'{feature_name}_source': '',
            f'{feature_name}_switch_pos': -1,
            f'{feature_name}_best_identity': 0.0,
            f'{feature_name}_second_best_identity': 0.0,
            f'{feature_name}_confidence': 0.0,
            f'{feature_name}_recombination': 'no_data',
        }

    # Apply the minimum-gap rule: a chunk whose best hit is NOT to the expected
    # chr_end only counts as "switched" if the best-hit pident beats the
    # best-to-expected pident by at least MIN_SWITCH_GAP_PCT. Chunks whose best
    # is another chr_end but within the gap are relabeled as matching expected,
    # so that duplicated/near-duplicated regions (where BLAST ties between
    # chr_ends) don't trip the consecutive-chunk switch detector.
    effective_sources = []  # list of (pos, source_after_gap_rule)
    for pos, info in chunk_hits:
        src = info['source']
        if src != expected_chr_end:
            expected_pid = info.get('expected_pident', 0.0)
            if (info['pident'] - expected_pid) < MIN_SWITCH_GAP_PCT:
                src = expected_chr_end
        effective_sources.append((pos, src))

    # Count chunks matching each (effective) source
    source_counts = {}
    source_identities = {}
    for i, (pos, info) in enumerate(chunk_hits):
        src = effective_sources[i][1]
        source_counts[src] = source_counts.get(src, 0) + 1
        source_identities.setdefault(src, []).append(info['pident'])

    n_chunks = len(chunk_hits)
    best_source = max(source_counts, key=source_counts.get)
    best_avg_identity = sum(source_identities[best_source]) / len(source_identities[best_source])

    # Second-best source
    second_source = ''
    second_avg_identity = 0.0
    remaining = {k: v for k, v in source_counts.items() if k != best_source}
    if remaining:
        second_source = max(remaining, key=remaining.get)
        second_avg_identity = sum(source_identities[second_source]) / len(source_identities[second_source])

    # Detect switch point: require MIN_SWITCH_CHUNKS consecutive chunks
    # matching a non-expected source before calling a switch.  A real
    # recombination produces a clean split (first half = original source,
    # second half = new source).  Isolated mismatched chunks are noise.
    switch_chunk = -1
    switch_source = ''
    sources_in_order = effective_sources

    # Walk chunks looking for a run of MIN_CONSECUTIVE_SWITCH from a new source
    run_start = -1
    run_source = ''
    run_len = 0
    for i, (pos, src) in enumerate(sources_in_order):
        if src != expected_chr_end:
            if src == run_source:
                run_len += 1
            else:
                run_start = i
                run_source = src
                run_len = 1
            if run_len >= MIN_SWITCH_CHUNKS and switch_chunk < 0:
                switch_chunk = run_start
                switch_source = run_source
        else:
            run_source = ''
            run_len = 0

    # If a switch was found, verify: majority of chunks after switch_chunk
    # should match the new source (tolerance for noise)
    if switch_chunk >= 0:
        post_switch = sources_in_order[switch_chunk:]
        n_match_new = sum(1 for _, s in post_switch if s == switch_source)
        if n_match_new < len(post_switch) * 0.5:
            switch_chunk = -1  # not a clean split, likely noise
            switch_source = ''

    # Determine recombination status
    most_match_expected = (source_counts.get(expected_chr_end, 0) / n_chunks) >= 0.90
    if most_match_expected and switch_chunk < 0:
        recomb_status = 'no_change'
    elif switch_chunk >= 0:
        recomb_status = 'switch_detected'
    elif best_source != expected_chr_end and source_counts[best_source] >= MIN_SWITCH_CHUNKS:
        recomb_status = 'full_switch'
    elif best_source != expected_chr_end:
        # One or two chunks name another end (a tie can even make one chunk the plurality):
        # less than a switch needs. No call; spacer_plurality_source keeps the other end.
        recomb_status = 'no_data'
    else:
        recomb_status = 'no_change'

    # Confidence: Factor 2 (separation between best and second-best)
    if second_avg_identity > 0:
        separation = (best_avg_identity - second_avg_identity) / max(best_avg_identity, 1)
    else:
        separation = 1.0

    distinctiveness = DISTINCTIVENESS.get(feature_name, 0.5)
    confidence = distinctiveness * separation

    # v2: `separation` compares the mean identity of the chunks assigned to
    # the best source with the mean identity of the chunks assigned to the
    # second source -- two different sets of chunks, both ~99% -- so it is
    # ~0 (or negative) for every real switch. Score the switch by what defined
    # it instead: the mean per-chunk identity advantage of the new source over
    # the expected end across the switched chunks (a 10-point gap = full
    # confidence; the 3-point detection threshold ~ 0.27).
    if ATTRIBUTION_MODE == 'v2' and recomb_status != 'no_change':
        new_src = switch_source if switch_chunk >= 0 else best_source
        gaps = [info['pident'] - info.get('expected_pident', 0.0)
                for i, (pos, info) in enumerate(chunk_hits) if effective_sources[i][1] == new_src]
        mean_gap = (sum(gaps) / len(gaps)) if gaps else 0.0
        confidence = distinctiveness * max(0.0, min(1.0, mean_gap / 10.0))

    if recomb_status == 'no_change':
        confidence = 0.95
    elif recomb_status == 'no_data':
        confidence = 0.0

    # Compute feature region on the read from chunk positions
    all_positions = [pos for pos, info in chunk_hits]
    feat_start = min(all_positions)
    feat_end = max(all_positions) + CHUNK_SIZE  # end of last chunk

    # Switch position in read coordinates (bp, not chunk index)
    switch_read_pos = -1
    if switch_chunk >= 0 and switch_chunk < len(chunk_hits):
        switch_read_pos = chunk_hits[switch_chunk][0]

    # Source of the feature. legacy: plurality over ALL chunks (a recombinant
    # segment shorter than half the feature is labelled with the original
    # end). v2: when a switch was detected the source is the post-breakpoint
    # segment; the plurality is kept alongside for reference.
    if recomb_status == 'no_change':
        source = expected_chr_end
    elif recomb_status == 'no_data':
        source = ''
    elif ATTRIBUTION_MODE == 'v2' and switch_chunk >= 0 and switch_source:
        source = switch_source
    else:
        source = best_source

    return {
        f'{feature_name}_start': feat_start,
        f'{feature_name}_end': feat_end,
        f'{feature_name}_size': feat_end - feat_start,
        f'{feature_name}_source': source,
        f'{feature_name}_plurality_source': best_source if recomb_status != 'no_change' else expected_chr_end,
        f'{feature_name}_switch_pos': switch_read_pos,
        f'{feature_name}_best_identity': round(best_avg_identity, 2),
        f'{feature_name}_second_best_identity': round(second_avg_identity, 2),
        f'{feature_name}_confidence': round(confidence, 4),
        f'{feature_name}_recombination': recomb_status,
    }

# ---------------------------------------------------------------------------
# Y prime analysis
# ---------------------------------------------------------------------------

Y_PRIME_ID_LEVEL = 'family'   # 'family' -> ID2 ; 'variant' -> ID2_Red-Light (curated libraries only)


def parse_y_prime_header(header):
    """Parse Y prime FASTA header like >Y_Prime_chr2L1#Short/Solo/ID4_Green-Light.

    The ID used for array comparison is the family (ID4) by default. Curated
    libraries carry a second level, the colour shade (ID4_Green-Light vs
    ID4_Green-Dark = sequence variants a few SNPs apart); --y-prime-id-level
    variant keeps that level so those variants are told apart on reads."""
    header = header.lstrip('>')
    name_part, class_part = (header.split('#', 1) + [''])[:2]
    y_id, color_group = '', ''
    if class_part:
        parts = class_part.split('/')
        if len(parts) >= 3:
            color_group = parts[2]
            y_id = color_group if Y_PRIME_ID_LEVEL == 'variant' else color_group.split('_', 1)[0]
    return {'id': y_id, 'color_group': color_group, 'origin': name_part, 'full_name': header.split()[0]}


def build_y_prime_info(y_prime_lib_fasta):
    """Parse Y prime library. Returns {seq_name: info_dict}."""
    name_to_info = {}
    with open(y_prime_lib_fasta) as fh:
        for line in fh:
            if line.strip().startswith('>'):
                info = parse_y_prime_header(line.strip())
                name_to_info[info['full_name']] = info
    return name_to_info


def get_reference_y_prime_order(features, name_to_info):
    """Get day0 Y prime order for this chr end from BED + library info.

    Sort by Y_Prime position number (1, 2, 3...) from the BED feature name,
    NOT by genomic coordinate. Y_Prime_1 is always anchor-proximal regardless
    of strand (L-arm features are on minus strand with reversed coordinates).
    """
    yp_features = [f for f in features if f['feature_type'] == 'y_prime']
    # Sort by the position number in the name (e.g., chr14L_Y_Prime_3 -> 3)
    def _yp_sort_key(f):
        m = re.search(r'_Y_Prime_(\d+)', f['name'])
        return int(m.group(1)) if m else 0
    yp_features.sort(key=_yp_sort_key)

    location_to_id = {}
    for info in name_to_info.values():
        for loc in parse_origin_locations(info.get('origin', '')):
            location_to_id.setdefault(loc, info.get('id', ''))

    result = []
    for f in yp_features:
        feat_name = f['name']
        # e.g. "chr4R_Y_Prime_3" -> ("chr4R", 3)
        m = re.match(r'(chr\d+[LR])_Y_Prime_(\d+)', feat_name)
        y_id = location_to_id.get((m.group(1), int(m.group(2))), '') if m else ''
        if not y_id:
            # Unresolvable in the library: every read at this end would look
            # like a "1st Y' Change". Fall back to the feature name but count
            # it so main() can warn / abort (--strict-lib).
            y_id = feat_name
            UNRESOLVED_REFERENCE_YPRIMES.append(feat_name)
        result.append({'feature_name': feat_name, 'id': y_id, 'start': f['start'], 'end': f['end']})
    return result


UNRESOLVED_REFERENCE_YPRIMES = []   # filled by get_reference_y_prime_order


# ---------------------------------------------------------------------------
# Y' library helpers (v2)
# ---------------------------------------------------------------------------

def parse_origin_locations(origin):
    """'Y_Prime_chr12R2,3,4,5;chr4R1,2,3,4,6,7' -> [('chr12R',2), ..., ('chr4R',7)]."""
    out = []
    body = origin.replace('Y_Prime_', '', 1)
    for group in body.split(';'):
        gm = re.match(r'(chr\d+[LR])([\d,]+)', group.strip())
        if not gm:
            continue
        for p in gm.group(2).split(','):
            if p:
                out.append((gm.group(1), int(p)))
    return out


def build_reference_arrays(name_to_info):
    """{chr_end: [ID at position 1, ID at position 2, ...]} for every end in the library."""
    per_end = {}
    for info in name_to_info.values():
        for ce, pos in parse_origin_locations(info.get('origin', '')):
            per_end.setdefault(ce, {})[pos] = info.get('id', '')
    return {ce: [d[k] for k in sorted(d)] for ce, d in per_end.items()}


def _norm_end(s):
    """'chr10L' -> (10, 'L'); 'chr4' / 'chr4_extended' -> (4, None); other -> (None, None)."""
    m = re.match(r'chr(\d+)([LR])?', str(s))
    if not m:
        return (None, None)
    return (int(m.group(1)), m.group(2))


def _same_end(a, b):
    """Loose equality: same chromosome, and arms equal or one of them unknown."""
    ca, aa = _norm_end(a)
    cb, ab = _norm_end(b)
    if ca is None or cb is None or ca != cb:
        return False
    return aa is None or ab is None or aa == ab


def _is_contiguous(needle, hay):
    n = len(needle)
    return n > 0 and any(hay[i:i + n] == needle for i in range(len(hay) - n + 1))


def _rotations(seq):
    return [seq[i:] + seq[:i] for i in range(1, len(seq))]


def _longest_contiguous_overlap(window, arr):
    """Length of the longest sub-window of `window` that occurs verbatim in `arr`."""
    n = len(window)
    for L in range(n, 0, -1):
        for i in range(0, n - L + 1):
            if _is_contiguous(window[i:i + L], arr):
                return L
    return 0


def _periodic_unit(seq):
    """Smallest unit u (len >= 2) such that seq is a prefix of u repeated at
    least twice; None if seq is not periodic."""
    n = len(seq)
    for k in range(2, n // 2 + 1):
        u = seq[:k]
        if all(seq[i] == u[i % k] for i in range(n)):
            return u
    return None


# A circle excised from an end can re-insert in any phase, so a rotation of a
# donor's array is as good a fingerprint as the array itself; ties between
# ends are then broken by how much of the window they carry verbatim.
MATCH_KIND_RANK = {'contiguous': 0, 'rotation': 0, 'periodic': 1}


def _longest_run(arr, x):
    best = cur = 0
    for v in arr:
        cur = cur + 1 if v == x else 0
        best = max(best, cur)
    return best


def match_gained_array(gained, ref_arrays):
    """Match a gained Y' segment (anchor-to-telomere order) against every
    reference end's array. Returns {chr_end: kind} with kind in
      contiguous  gained is an ordered contiguous piece of the end's array
      rotation    a cyclic rotation of gained is (circle excised from that end,
                  re-inserted in a different phase)
      periodic    gained is >= 2 repeats of a unit that is a contiguous piece
                  of the end's array (rolling-circle amplification), or a run
                  of one ID longer than any run of it at that end
    A single Y' matches every end that carries that ID ('contiguous'); it can
    only become a fingerprint when the ID exists at exactly one end (e.g. a
    strain-specific variant in a curated library)."""
    if not gained:
        return {}
    if len(gained) == 1:
        return {ce: 'contiguous' for ce, arr in ref_arrays.items() if gained[0] in arr}
    matches = {}
    if len(set(gained)) == 1:                      # homopolymer run: ID1,ID1,ID1,...
        x, n = gained[0], len(gained)
        for ce, arr in ref_arrays.items():
            run = _longest_run(arr, x)
            if run >= n:
                matches[ce] = 'contiguous'
            elif run >= 2:
                matches[ce] = 'periodic'
        return matches
    unit = _periodic_unit(gained)
    for ce, arr in ref_arrays.items():
        if _is_contiguous(gained, arr):
            matches[ce] = 'contiguous'
        elif any(_is_contiguous(r, arr) for r in _rotations(gained)):
            matches[ce] = 'rotation'
        elif unit and (_is_contiguous(unit, arr) or any(_is_contiguous(r, arr) for r in _rotations(unit))):
            matches[ce] = 'periodic'
    return matches


def find_fingerprint(gained, ref_arrays, self_end):
    """Longest-window search: try the whole gained segment, then every shorter
    window (longest first, anchor-proximal first) down to 2 Y', and stop at the
    first window that matches any end. Among the matching ends only the best
    kind (contiguous > rotation > periodic) counts.

    Returns dict with
      window, matched_len, best_kind, matches (all ends for that window),
      best (ends at the best kind), self_match (self_end among best),
      source ('' unless exactly one non-self end is at the best kind and the
              self end is not), specificity (1 / n best-kind ends)."""
    empty = {'window': [], 'matched_len': 0, 'best_kind': '', 'matches': {}, 'best': [],
             'self_match': False, 'source': '', 'specificity': 0.0}
    n = len(gained)
    if n == 0:
        return empty
    if n == 1:
        matches = match_gained_array(gained, ref_arrays)
        if not matches:
            return empty
        return _rank_matches(gained, 1, matches, ref_arrays, self_end)
    # Two passes: heterogeneous windows first (longest first), then homopolymer
    # runs. A run of one ID says only "an end with >= 2 adjacent copies", so
    # it must not out-rank a shorter but structured window (e.g. ID2,ID1,ID2,ID1
    # followed by a long ID2 run is attributed by the alternation, not the run).
    passes = ([lambda w: len(set(w)) > 1] if len(set(gained)) > 1 else []) + [lambda w: len(set(w)) == 1]
    for accept in passes:
        for L in range(n, 1, -1):
            for i in range(0, n - L + 1):
                window = gained[i:i + L]
                if not accept(window):
                    continue
                matches = match_gained_array(window, ref_arrays)
                if not matches:
                    continue
                return _rank_matches(window, L, matches, ref_arrays, self_end)
    return empty


def _rank_matches(window, L, matches, ref_arrays, self_end):
    """Rank the ends matching one window by kind, then by how much of the
    window they carry verbatim: a rolling-circle product ABABAB is attributed
    to the end that natively holds ABAB rather than to one with a lone AB."""
    score = {ce: (MATCH_KIND_RANK[k], -_longest_contiguous_overlap(window, ref_arrays[ce]))
             for ce, k in matches.items()}
    top = min(score.values())
    best = sorted(ce for ce, s in score.items() if s == top)
    best_kind = next(k for k, r in MATCH_KIND_RANK.items() if r == top[0])
    self_match = self_end in best
    non_self = [ce for ce in best if ce != self_end]
    source = non_self[0] if (len(non_self) == 1 and not self_match) else ''
    return {'window': window, 'matched_len': L, 'best_kind': best_kind, 'matches': matches,
            'best': best, 'self_match': self_match, 'source': source,
            'specificity': 1.0 / len(best)}


# ---------------------------------------------------------------------------
# X-element analysis (whole-region BLAST against clustered library)
# ---------------------------------------------------------------------------

def parse_x_element_header(header):
    """Parse a clustered x-element header like 'X_Element_chr9L;chr10L#ID3_Green'."""
    h = header.lstrip('>').split()[0]
    name_part, class_part = (h.split('#', 1) + [''])[:2]
    cluster_id, color = '', ''
    if class_part:
        parts = class_part.split('_', 1)
        cluster_id = parts[0]
        color = parts[1] if len(parts) > 1 else ''
    body = name_part.replace('X_Element_', '', 1)
    members = [m for m in body.split(';') if m]
    return {
        'cluster_id': cluster_id,
        'color': color,
        'members': members,
        'rep_chr_end': members[0] if members else '',
        'full_name': h,
    }


def build_x_element_info(x_element_lib_fasta):
    """Parse the clustered x-element library FASTA. Returns {full_name: info}."""
    info_map = {}
    if not x_element_lib_fasta or not os.path.exists(x_element_lib_fasta):
        return info_map
    with open(x_element_lib_fasta) as fh:
        for line in fh:
            if line.startswith('>'):
                info = parse_x_element_header(line.strip())
                info_map[info['full_name']] = info
    return info_map


def expected_x_cluster_id(x_cluster_info, expected_chr_end):
    """Find the cluster ID whose member list contains the expected chr_end."""
    for info in x_cluster_info.values():
        if expected_chr_end in info['members']:
            return info['cluster_id']
    return ''


def mark_axis_not_in_library(result, axis):
    """Turn an axis result ('spacer' or 'x_element') into the not-in-library state. The source
    is cleared; coordinates are kept (the X span bounds the spacer walk)."""
    out = dict(result)
    out[f'{axis}_recombination'] = AXIS_NOT_IN_LIBRARY
    out[f'{axis}_source'] = ''
    return out


def not_in_library_spacer_result():
    return {'spacer_start': -1, 'spacer_end': -1, 'spacer_size': 0, 'spacer_source': '',
            'spacer_switch_pos': -1, 'spacer_best_identity': 0.0, 'spacer_second_best_identity': 0.0,
            'spacer_confidence': 0.0, 'spacer_recombination': AXIS_NOT_IN_LIBRARY,
            'spacer_plurality_source': '', 'spacer_quick_check_skipped': False}


def library_chr_ends(fasta_path):
    """Chromosome ends named in a library FASTA's headers."""
    ends = set()
    if fasta_path and os.path.exists(fasta_path):
        with open(fasta_path) as fh:
            for line in fh:
                if line.startswith('>'):
                    ends.add(_subject_to_chr_end(line[1:].split()[0]))
    return ends


def axes_in_day0_labels(features):
    """(x_in_library, spacer_in_library) for one end from its day-0 BED features. The X and
    spacer libraries are built from exactly these rows (make_x_element_sequences keeps
    x_core / x_variable, make_chopped_spacer_sequences keeps the spacer), so an end without
    them has no library entry."""
    types = {f['feature_type'] for f in features}
    return bool(types & {'x_core', 'x_variable'}), 'spacer' in types


def merge_qc_flags(*parts):
    """Join ';'-separated qc flag strings, dropping duplicates (reprocessing must not repeat them)."""
    out = []
    for part in parts:
        for flag in str(part or '').split(';'):
            if flag and flag not in out:
                out.append(flag)
    return ';'.join(out)


def _empty_x_result(expected_chr_end):
    return {
        'x_element_start': -1,
        'x_element_end': -1,
        'x_element_size': 0,
        'x_element_source': expected_chr_end,
        'x_element_switch_pos': -1,
        'x_element_best_identity': 0.0,
        'x_element_second_best_identity': 0.0,
        'x_element_confidence': 0.0,
        'x_element_recombination': 'no_data',
        'x_element_cluster_id': '',
    }


def analyze_x_element_whole_region(read_seqs, x_element_lib, expected_chr_end,
                                   x_cluster_info, expected_cluster_id,
                                   tmp_dir, threads=4):
    """Whole-region BLAST of every read against the clustered x-element library.

    For each read, pick the best hit by bitscore, extract the cluster ID from the
    hit's header, and decide recombination by cluster-ID equality. Returns
    {read_id: x_result_dict} mirroring the shape of analyze_chunks() output.
    """
    import subprocess

    if not read_seqs or not x_element_lib or not os.path.exists(x_element_lib):
        return {rid: _empty_x_result(expected_chr_end) for rid in read_seqs}

    # Synthetic short names guard against the same header-length issue that bit
    # RepeatMasker earlier; BLAST also handles long IDs but keeps things tidy.
    id_to_short = {rid: f'r{i}' for i, rid in enumerate(read_seqs.keys())}
    short_to_id = {v: k for k, v in id_to_short.items()}

    reads_fa = os.path.join(tmp_dir, 'x_reads.fa')
    with open(reads_fa, 'w') as fh:
        for rid, seq in read_seqs.items():
            fh.write(f'>{id_to_short[rid]}\n{seq}\n')

    db = os.path.join(tmp_dir, 'xdb')
    subprocess.run(['makeblastdb', '-in', x_element_lib, '-dbtype', 'nucl', '-out', db],
                   check=True, capture_output=True)
    blast_out = os.path.join(tmp_dir, 'x_hits.tsv')
    subprocess.run(['blastn', '-query', reads_fa, '-db', db,
                    '-outfmt', '6 qseqid sseqid pident length qstart qend bitscore slen',
                    # every cluster (a few dozen), so the read's hit to its own X is reported
                    '-evalue', '1e-10', '-max_target_seqs', '100',
                    '-num_threads', str(threads), '-out', blast_out],
                   check=True, capture_output=True)

    # Map sseqid (first word of library header) -> cluster info
    subj_to_info = {}
    for full_header, info in x_cluster_info.items():
        subj_to_info[full_header.split()[0]] = info

    from collections import defaultdict
    per_read_hits = defaultdict(list)
    with open(blast_out) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8:
                continue
            q, s, pid, alen, qs, qe, bs, slen = parts
            rid = short_to_id.get(q)
            if rid is None:
                continue
            info = subj_to_info.get(s)
            if info is None:
                continue
            per_read_hits[rid].append({
                'pident': float(pid),
                'length': int(alen),
                'qstart': int(qs),
                'qend': int(qe),
                'bitscore': float(bs),
                'subject_len': int(slen),
                'cluster_id': info['cluster_id'],
                'members': info['members'],
                'rep_chr_end': info['rep_chr_end'],
            })

    return {rid: call_x_element(per_read_hits.get(rid, []), expected_chr_end, expected_cluster_id)
            for rid in read_seqs}


def call_x_element(hits, expected_chr_end, expected_cluster_id):
    """call_x_element_hits, or the not-in-library state when the end has no cluster of its own
    (expected_cluster_id empty): without it every hit would look like a switch."""
    result = call_x_element_hits(hits, expected_chr_end, expected_cluster_id)
    return result if expected_cluster_id else mark_axis_not_in_library(result, 'x_element')


def call_x_element_hits(hits, expected_chr_end, expected_cluster_id):
    """One read's X-element call from its BLAST hits against the clustered library.
    hits: [{'pident', 'length', 'qstart', 'qend', 'bitscore', 'cluster_id', 'members',
    'rep_chr_end', 'subject_len'}]. The best hit by bitscore names the X; a hit to another
    cluster is a switch only if it covers X_MIN_SWITCH_COVERAGE of that library X
    (else no_data) and beats the read's best hit to its own cluster by
    X_MIN_SWITCH_GAP_PCT identity points (else no_change)."""
    hits = sorted(hits, key=lambda h: -h['bitscore'])
    if not hits:
        return _empty_x_result(expected_chr_end)

    best = hits[0]
    second_pid = 0.0
    for h in hits[1:]:
        if h['cluster_id'] != best['cluster_id']:
            second_pid = h['pident']
            break

    observed_cluster = best['cluster_id']
    same_cluster = (observed_cluster == expected_cluster_id) if expected_cluster_id else False

    if same_cluster:
        recomb = 'no_change'
        source = expected_chr_end
    else:
        recomb = 'full_switch'
        source = best['members'][0] if best['members'] else best['rep_chr_end']
        own = [h for h in hits if expected_cluster_id and h['cluster_id'] == expected_cluster_id]
        subject_len = best.get('subject_len') or 0
        if subject_len and best['length'] < X_MIN_SWITCH_COVERAGE * subject_len:
            empty = _empty_x_result(expected_chr_end)
            empty['x_element_best_identity'] = round(best['pident'], 2)
            empty['x_element_cluster_id'] = observed_cluster
            return empty
        if own and best['pident'] - own[0]['pident'] < X_MIN_SWITCH_GAP_PCT:
            recomb = 'no_change'
            source = expected_chr_end

    gap = max(best['pident'] - second_pid, 0.0)
    # Scale to [0,1]: stronger ID + bigger gap between clusters -> higher confidence.
    confidence = min(1.0, (best['pident'] / 100.0) * (0.5 + gap / 20.0))

    qs_v, qe_v = best['qstart'], best['qend']
    x_start, x_end = min(qs_v, qe_v), max(qs_v, qe_v)

    return {
        'x_element_start': x_start,
        'x_element_end': x_end,
        'x_element_size': x_end - x_start,
        'x_element_source': source,
        'x_element_switch_pos': -1,
        'x_element_best_identity': round(best['pident'], 2),
        'x_element_second_best_identity': round(second_pid, 2),
        'x_element_confidence': round(confidence, 4),
        'x_element_recombination': recomb,
        'x_element_cluster_id': observed_cluster,
    }


def repeatmasker_y_primes(read_seqs, y_prime_lib, tmp_dir, threads=4):
    """Run RepeatMasker on all reads against the Y prime library.

    RepeatMasker is more accurate than BLAST for Y prime ID assignment,
    especially for Short Y primes in the same size class (e.g., ID1 vs ID4).

    Returns per-read Y prime hits: {read_id: [hit_dict, ...]}
    Each hit_dict has: read_id, y_prime_name, match_start, match_end,
                       sw_score, divergence_pct
    """
    import subprocess

    if not read_seqs:
        return {}

    # RepeatMasker's FastaDB rejects sequence identifiers longer than 50
    # characters (aborts with exit 25, "sequence identifier which is too long").
    # Some upstream reads carry compound IDs like "<uuid1>;<uuid2>" (73 chars).
    # Write the FASTA with synthetic short names (r0, r1, ...) and map back
    # when parsing hits. The mapping is local to this invocation.
    id_to_short = {rid: f'r{i}' for i, rid in enumerate(read_seqs.keys())}
    short_to_id = {short: rid for rid, short in id_to_short.items()}

    reads_fasta = os.path.join(tmp_dir, 'all_reads.fasta')
    with open(reads_fasta, 'w') as fh:
        for read_id, seq in read_seqs.items():
            fh.write(f'>{id_to_short[read_id]}\n{seq}\n')

    rm_dir = os.path.join(tmp_dir, 'repeatmasker_y')
    os.makedirs(rm_dir, exist_ok=True)

    # RepeatMasker's `-pa N` spawns N parallel RM instances and partitions the
    # input FASTA over them. When N exceeds the number of reads it can crash
    # with SIGABRT (exit 134) because there's nothing to partition. Cap at
    # read count.
    pa = max(1, min(threads, len(read_seqs)))

    # Use absolute paths in the cmd so we can set cwd=rm_dir below without
    # breaking relative path resolution. RepeatMasker creates RM_<pid>.<timestamp>
    # working dirs in its cwd (the -dir flag only controls outputs); pinning
    # cwd to rm_dir keeps those work dirs contained instead of polluting the
    # project root.
    cmd = [
        'RepeatMasker',
        os.path.abspath(reads_fasta),
        '-lib', os.path.abspath(y_prime_lib),
        '-s',                   # slow/sensitive search
        '-pa', str(pa),
        '--cutoff', '1000',
        '-no_is',               # skip bacterial insertion element check
        '-norna',               # skip RNA repeat check
        '-dir', os.path.abspath(rm_dir),
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, cwd=rm_dir)
    except subprocess.CalledProcessError as e:
        stderr = e.stderr.decode(errors='replace') if e.stderr else ''
        stdout_tail = (e.stdout.decode(errors='replace') if e.stdout else '')[-1500:]
        raise RuntimeError(
            f"RepeatMasker failed (exit {e.returncode}) for {len(read_seqs)} read(s) with -pa {pa}.\n"
            f"Command: {' '.join(cmd)}\n"
            f"---- stderr ----\n{stderr}\n"
            f"---- stdout (tail) ----\n{stdout_tail}"
        ) from e

    # Parse the .out file
    out_file = os.path.join(rm_dir, os.path.basename(reads_fasta) + '.out')
    if not os.path.exists(out_file):
        return {}

    per_read = {}
    with open(out_file) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('SW') or line.startswith('-'):
                continue
            parts = line.split()
            if len(parts) < 15:
                continue
            # RepeatMasker .out columns (0-indexed):
            # 0:SW_score 1:div% 2:del% 3:ins% 4:read_id
            # 5:match_start 6:match_end 7:leftover 8:strand
            # 9:y_prime_name 10:y_prime_group
            # 11:match_start_on_yprime 12:match_end_on_yprime
            # 13:leftover_on_yprime 14:match_id
            y_prime_name = parts[9]
            if 'Y_Prime' not in y_prime_name:
                continue

            # Reconstruct the full name as used in the library FASTA headers
            # e.g. "Y_Prime_chr8L1" + "#" + "Short/Solo/ID1_Gray"
            y_prime_group = parts[10] if len(parts) > 10 else ''
            full_name = f'{y_prime_name}#{y_prime_group}' if y_prime_group else y_prime_name

            short_read_id = parts[4]
            # Translate the synthetic short id back to the original read_id.
            read_id = short_to_id.get(short_read_id, short_read_id)
            match_start = int(parts[5])
            match_end = int(parts[6])
            sw_score = int(parts[0])
            div_pct = float(parts[1])
            match_id = parts[14] if len(parts) > 14 else ''

            hit = {
                'read_id': read_id,
                'y_prime_name': full_name,
                'match_start': match_start,
                'match_end': match_end,
                'sw_score': sw_score,
                'divergence_pct': div_pct,
                'match_id': match_id,
            }
            per_read.setdefault(read_id, []).append(hit)

    # Merge fragments with the same match_id (RepeatMasker splits alignments
    # across gaps but assigns them the same match_id). The GitHub TeloTracker
    # deduplicates by unique(y_prime_id + match_id); we merge into one hit
    # spanning the full range.
    merged = {}
    for rid, hits in per_read.items():
        by_match_id = {}
        for hit in hits:
            mid = (hit['y_prime_name'], hit['match_id'])
            if mid not in by_match_id:
                by_match_id[mid] = dict(hit)
            else:
                existing = by_match_id[mid]
                existing['match_start'] = min(existing['match_start'], hit['match_start'])
                existing['match_end'] = max(existing['match_end'], hit['match_end'])
                existing['sw_score'] = max(existing['sw_score'], hit['sw_score'])
        merged[rid] = list(by_match_id.values())

    # Deduplicate overlapping hits from different library entries (keep best SW score)
    deduped = {}
    for rid, hits in merged.items():
        hits.sort(key=lambda h: h['sw_score'], reverse=True)
        kept = []
        for hit in hits:
            overlaps = False
            for k in kept:
                ov_start = max(hit['match_start'], k['match_start'])
                ov_end = min(hit['match_end'], k['match_end'])
                hit_len = hit['match_end'] - hit['match_start']
                if hit_len > 0 and ov_end > ov_start and (ov_end - ov_start) > 0.5 * hit_len:
                    overlaps = True
                    break
            if not overlaps:
                kept.append(hit)
        deduped[rid] = kept

    return deduped


def compare_y_prime_arrays(observed_array, ref_y_primes, name_to_info, ref_arrays=None, chr_end=''):
    """Position-by-position comparison of an observed Y' ID array (anchor-to-
    telomere order) with the reference array of this end, plus (v2) the
    full-array fingerprint match of the gained segment against every end.

    A read with fewer copies than the reference is a Loss only when its copies equal the
    reference's first copies; a mismatch within them is a change at that position, like
    in any other array (strict prefix rule).

    Returns the y_prime_* status columns (positions/coordinates are added by
    analyze_y_primes, which owns the RepeatMasker hits)."""
    n_obs = len(observed_array)
    divergence_idx = -1
    expected_at_div = ''
    found_at_div = ''
    downstream_consistent = True
    status = 'No Change'

    if n_obs == 0 and len(ref_y_primes) == 0:
        status = 'No Change'
    elif n_obs == 0 and len(ref_y_primes) > 0:
        divergence_idx = 0
        expected_at_div = ref_y_primes[0]['id']
        found_at_div = 'None'
        status = "Y' Loss"
    elif n_obs > 0 and len(ref_y_primes) == 0:
        divergence_idx = 0
        expected_at_div = 'None'
        found_at_div = observed_array[0]
        status = "Y' Gain"
    else:
        for i in range(len(ref_y_primes)):
            if i >= n_obs:
                break
            if observed_array[i] != ref_y_primes[i]['id']:
                divergence_idx = i
                expected_at_div = ref_y_primes[i]['id']
                found_at_div = observed_array[i]
                if i + 1 < n_obs:
                    first_new = observed_array[i]
                    for j in range(i + 1, n_obs):
                        if observed_array[j] != first_new:
                            downstream_consistent = False
                            break
                status = "1st Y' Change" if i == 0 else "Y' Recombination"
                break
        if status == 'No Change' and n_obs > len(ref_y_primes):
            # Divergence starts at the first extra Y prime beyond the reference
            divergence_idx = len(ref_y_primes)
            expected_at_div = 'None'
            found_at_div = observed_array[divergence_idx] if divergence_idx < n_obs else ''
            status = "Y' Gain"
        elif status == 'No Change' and n_obs < len(ref_y_primes):
            # Every copy matches the reference's first copies: the distal ones are lost.
            divergence_idx = n_obs
            expected_at_div = ref_y_primes[divergence_idx]['id']
            status = "Y' Loss"

    compatible_ends = find_compatible_ends(observed_array, name_to_info)

    # --- v2: fingerprint of the gained segment -------------------------------
    gained = []
    fp = {'window': [], 'matched_len': 0, 'best_kind': '', 'matches': {}, 'best': [],
          'self_match': False, 'source': '', 'specificity': 0.0}
    if ATTRIBUTION_MODE == 'v2' and ref_arrays and status in ("Y' Gain", "1st Y' Change", "Y' Recombination"):
        gained = observed_array[divergence_idx:] if divergence_idx >= 0 else []
        fp = find_fingerprint(gained, ref_arrays, chr_end)

    return {
        'y_prime_observed_array': ','.join(observed_array) if observed_array else '',
        'y_prime_recombination_status': status,
        'y_prime_reference_count': len(ref_y_primes),
        'y_prime_divergence_idx': divergence_idx,
        'y_prime_expected_at_divergence': expected_at_div,
        'y_prime_found_at_divergence': found_at_div,
        'y_prime_downstream_consistent': downstream_consistent,
        'y_prime_compatible_ends': ','.join(compatible_ends),
        'y_prime_gained_segment': ','.join(gained),
        'y_prime_fingerprint_window': ','.join(fp['window']),
        'y_prime_fingerprint_len': fp['matched_len'],
        'y_prime_fingerprint_kind': fp['best_kind'],
        'y_prime_array_matches': ';'.join(f'{ce}:{k}' for ce, k in sorted(fp['matches'].items())),
        'y_prime_self_match': fp['self_match'],
        'y_prime_fingerprint_source': fp['source'],
        'y_prime_fingerprint_specificity': round(fp['specificity'], 3),
    }


def path_columns(tokens, divergence_idx, status, ref_tokens, chr_end):
    """(ID, ITS) path of the gained part of the array -> y_prime_path* columns."""
    empty = {'y_prime_path': '', 'y_prime_path_n_segments': 0, 'y_prime_path_primary_donor': '',
             'y_prime_path_primary_len': 0, 'y_prime_path_circles': '', 'y_prime_path_its_verified': 0,
             'y_prime_path_its_checked': 0}
    if ATTRIBUTION_MODE != 'v2' or not ref_tokens or status not in ("Y' Gain", "1st Y' Change", "Y' Recombination"):
        return empty
    if divergence_idx < 0 or divergence_idx >= len(tokens):
        return empty
    parsed = ypath.parse_path(tokens[divergence_idx:], ref_tokens, chr_end)
    return {'y_prime_path': ypath.format_path(parsed),
            'y_prime_path_n_segments': parsed['n_segments'],
            'y_prime_path_primary_donor': parsed.get('primary_donor', ''),
            'y_prime_path_primary_len': parsed.get('primary_len', 0),
            'y_prime_path_circles': ypath.format_circles(parsed),
            'y_prime_path_its_verified': parsed['its_verified'],
            'y_prime_path_its_checked': parsed['its_checked']}


def build_reference_tokens(bed_path, name_to_info):
    loc = {}
    for info in name_to_info.values():
        for l in parse_origin_locations(info.get('origin', '')):
            loc.setdefault(l, info.get('id', ''))
    try:
        return ypath.build_reference_tokens(bed_path, loc)
    except Exception as e:  # pragma: no cover
        print(f'  WARNING: could not build (ID, ITS) reference tokens: {e}', file=sys.stderr)
        return {}


# Y' copies from RepeatMasker hits. RepeatMasker reports one copy as several hits where the copy
# switches library entry (a recombinant Y', e.g. a 7172 ID13 5' end joined to an ID10 3' end) or
# where a stretch reads in reverse, and hits overlapping by less than half survive the
# de-duplication in repeatmasker_y_primes. Over the cut99.5 runs (352,421 reads with Y'), tandem
# copies sit 1-30 bp apart (median 9) and each covers a whole library Y'; the pieces of one copy
# abut or overlap and together span about one Y' (886 pairs within 7.8 kb, 676 of them in reads
# called "Y' Gain" only because one copy was counted twice; a copy carrying a ~400 bp reversed
# stretch spans 7.4 kb). A hit that is already a whole copy is never merged with a neighbour that
# merely abuts it: a whole short Y' followed by a 1 kb piece of the next copy also fits in 7.9 kb.
MIN_YPRIME_COPY_BP = 500          # shorter than this after merging = a fragment, not a copy
YPRIME_SAME_BASES_OVERLAP = 30    # hits overlapping by at least this much cover the same bases
YPRIME_ONE_COPY_FACTOR = 1.15     # x the longest library Y': the most the pieces of one copy span
YPRIME_COMPLETE_FRACTION = 0.95   # a hit this long relative to its library entry is a whole copy
Y_PRIME_LENGTHS = {}              # library entry name -> length (load_y_prime_lengths)


def load_y_prime_lengths(y_prime_lib_fasta):
    """{library entry name (header up to the first space): sequence length}."""
    lengths, name = {}, None
    with open(y_prime_lib_fasta) as fh:
        for line in fh:
            if line.startswith('>'):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def clean_y_prime_hits(hits, lengths=None):
    """RepeatMasker hits -> Y' copies. Consecutive hits are one copy when they overlap by at least
    YPRIME_SAME_BASES_OVERLAP bp, or when together they span no more than YPRIME_ONE_COPY_FACTOR x
    the longest library Y' and neither is already a whole copy (YPRIME_COMPLETE_FRACTION of the
    entry it matched). A merged copy takes the entry of the piece covering the most bases. Copies
    shorter than MIN_YPRIME_COPY_BP are then dropped.
    Returns (copies sorted by start, n_merged, n_dropped)."""
    lengths = Y_PRIME_LENGTHS if lengths is None else lengths
    longest = max(lengths.values()) if lengths else 0

    def span(h):
        return h['match_end'] - h['match_start'] + 1

    def complete(h):
        full = lengths.get(h['y_prime_name'])
        return bool(full) and span(h) >= YPRIME_COMPLETE_FRACTION * full

    copies, n_merged = [], 0
    for h in sorted(hits or [], key=lambda h: h['match_start']):
        h = dict(h)
        pieces = [(span(h), h['y_prime_name'])]
        if copies:
            c = copies[-1]
            overlap = c['match_end'] - h['match_start'] + 1
            joint = max(c['match_end'], h['match_end']) - c['match_start'] + 1
            if overlap >= YPRIME_SAME_BASES_OVERLAP or \
                    (longest and joint <= YPRIME_ONE_COPY_FACTOR * longest and not complete(c) and not complete(h)):
                c['match_end'] = max(c['match_end'], h['match_end'])
                c['_pieces'] += pieces
                c['y_prime_name'] = max(c['_pieces'])[1]
                n_merged += 1
                continue
        h['_pieces'] = pieces
        copies.append(h)
    kept = [c for c in copies if span(c) >= MIN_YPRIME_COPY_BP]
    for c in kept:
        del c['_pieces']
    return kept, n_merged, len(copies) - len(kept)


def analyze_y_primes(read_id, y_prime_hits, telo_side, ref_y_primes, name_to_info, ref_arrays=None, chr_end='',
                     ref_tokens=None):
    """Analyze Y primes for one read (RepeatMasker hits -> Y' copies -> observed array -> comparison)."""
    hits, n_merged, n_dropped = clean_y_prime_hits(y_prime_hits)
    if telo_side == 'beginning':
        hits = hits[::-1]

    # Observed Y prime array (anchor-to-telomere)
    observed_array = []
    for hit in hits:
        info = name_to_info.get(hit['y_prime_name'], {})
        observed_array.append(info.get('id', hit['y_prime_name']))

    cmp = compare_y_prime_arrays(observed_array, ref_y_primes, name_to_info, ref_arrays, chr_end)

    # Per-Y-prime positions on the read (anchor-to-telomere order)
    yp_positions = []
    yp_entries = []
    for hit in hits:
        info = name_to_info.get(hit['y_prime_name'], {})
        yp_id = info.get('id', hit['y_prime_name'])
        yp_positions.append(f"{yp_id}:{hit['match_start']}-{hit['match_end']}")
        # the library ENTRY this copy matched, e.g. 'chr13L4' or 'chr12R2,3,4,5;chr4R1,2,3,4,6,7'.
        # Entries are finer than any ID level, so recording them makes every coarser
        # grouping derivable afterwards without re-running RepeatMasker.
        yp_entries.append(re.sub(r'^Y_Prime_', '', info.get('origin', hit['y_prime_name'])))

    # Overall Y prime region on the read
    if hits:
        yp_region_start = min(h['match_start'] for h in hits)
        yp_region_end = max(h['match_end'] for h in hits)
    else:
        yp_region_start = -1
        yp_region_end = -1

    out = {
        'y_prime_count_on_read': len(hits),
        'y_prime_observed_array': cmp['y_prime_observed_array'],
        'y_prime_positions': ';'.join(yp_positions) if yp_positions else '',
        'y_prime_entries': '|'.join(yp_entries) if yp_entries else '',
        'y_prime_start': yp_region_start,
        'y_prime_end': yp_region_end,
        'y_prime_size': yp_region_end - yp_region_start if hits else 0,
    }
    out.update({k: v for k, v in cmp.items() if k != 'y_prime_observed_array'})
    tokens = ypath.read_tokens_from_hits([(h['match_start'], h['match_end'],
                                           name_to_info.get(h['y_prime_name'], {}).get('id', h['y_prime_name']))
                                          for h in hits], telo_side)
    out.update(path_columns(tokens, cmp['y_prime_divergence_idx'], cmp['y_prime_recombination_status'], ref_tokens, chr_end))
    # qc flags (popped into qc_flags by the caller)
    out['_qc_flags'] = ';'.join((['yprime_pieces_merged'] if n_merged else []) +
                                (['yprime_fragment_dropped'] if n_dropped else []))
    return out


def y_prime_hits_from_row(row, name_to_info):
    """Rebuild a read's Y' hits from its features row (y_prime_positions + y_prime_entries), so
    --reprocess-tsv runs analyze_y_primes exactly as the RepeatMasker path does."""
    origin_to_name = {re.sub(r'^Y_Prime_', '', info.get('origin', '')): name for name, info in name_to_info.items()}
    entries = str(row.get('y_prime_entries', '') or '').split('|')
    hits = []
    for i, p in enumerate(x for x in str(row.get('y_prime_positions', '') or '').split(';') if x):
        m = re.match(r'^(.+):(\d+)-(\d+)$', p)
        if not m:
            continue
        entry = entries[i] if i < len(entries) else ''
        hits.append({'y_prime_name': origin_to_name.get(entry, m.group(1)),
                     'match_start': int(m.group(2)), 'match_end': int(m.group(3))})
    return hits


def find_compatible_ends(observed_array, name_to_info):
    """Reference chr ends whose FIRST Y' ID equals the observed first Y' ID.

    v2 reads every location of every library record (a record such as
    'Y_Prime_chr12R2,3,4,5;chr4R1,2,3,4,6,7' names two ends); legacy only
    looked at the first chr_end / first position of the header, so chr4R was
    invisible in that example."""
    if not observed_array:
        return []
    first_observed = observed_array[0]

    chr_end_first_yp = {}
    if ATTRIBUTION_MODE == 'v2':
        for info in name_to_info.values():
            for ce, pos in parse_origin_locations(info.get('origin', '')):
                if ce not in chr_end_first_yp or pos < chr_end_first_yp[ce][0]:
                    chr_end_first_yp[ce] = (pos, info.get('id', ''))
    else:
        for seq_name, info in name_to_info.items():
            origin = info.get('origin', '')
            m = re.search(r'(chr\d+[LR])', origin)
            if not m:
                continue
            ce = m.group(1)
            pos_match = re.search(r'chr\d+[LR](\d+)', origin)
            pos = int(pos_match.group(1)) if pos_match else 0
            if ce not in chr_end_first_yp or pos < chr_end_first_yp[ce][0]:
                chr_end_first_yp[ce] = (pos, info.get('id', ''))

    compatible = [ce for ce, (_, yid) in chr_end_first_yp.items() if yid == first_observed]
    return sorted(compatible)

# ---------------------------------------------------------------------------
# Cross-feature reconciliation + confidence scoring
# ---------------------------------------------------------------------------

def reconcile_features(spacer_result, x_element_result, y_prime_result, supp_contigs, chr_end,
                       telo_info=None):
    """Compare results across features, name the donor end, compute overall confidence."""
    if ATTRIBUTION_MODE == 'v2':
        return reconcile_features_v2(spacer_result, x_element_result, y_prime_result, supp_contigs, chr_end, telo_info)
    out = reconcile_features_legacy(spacer_result, x_element_result, y_prime_result, supp_contigs, chr_end)
    out.update({'source_votes': '', 'source_tie': False, 'source_resolution': '',
                'recombination_mechanism': '', 'y_prime_donor': ''})
    return out


def _empty_votes():
    from collections import defaultdict
    return defaultdict(float)


# A supplementary alignment votes only when minimap2 placed it uniquely (shared subtelomeric blocks,
# Y' copies of one group and telomere repeats get MAPQ 0-20) and inside a chromosome end's labelled
# region (anchor -> tip), which also tells the arm: chr11R can support a chr11L read, where the
# contig name alone ('chr11') could never vote for the read's own chromosome.
SUPP_MIN_MAPQ = 20


def end_regions(day0_bed):
    """{contig: [(start, end, chr_end)]}: each end's span from its anchor to the contig tip."""
    regions = {}
    for r in read_label_bed(day0_bed):
        m = re.match(r'(chr\d+)([LR])_anchor$', r['name'])
        if not m:
            continue
        span = (0, r['end']) if m.group(2) == 'L' else (r['start'], 10 ** 12)
        regions.setdefault(r['contig'], []).append((span[0], span[1], m.group(1) + m.group(2)))
    return regions


def supplementary_ends(alignments, regions, chr_end):
    """Ends the read's supplementary alignments name, longest first. alignments: the
    'contig:start-end:mapq:aligned_bp' entries run_alignment.py writes. Kept: MAPQ >= SUPP_MIN_MAPQ,
    overlapping one end's region, not the read's own end."""
    out = []
    for a in str(alignments or '').split(';'):
        m = re.match(r'^(.+):(\d+)-(\d+):(\d+):\d+$', a)
        if not m or int(m.group(4)) < SUPP_MIN_MAPQ:
            continue
        contig, s, e = m.group(1), int(m.group(2)), int(m.group(3))
        for rs, re_, ce in regions.get(contig, regions.get(contig.replace('_extended', ''), [])):
            if s < re_ and rs < e and ce != chr_end and ce not in out:
                out.append(ce)
    return out


def load_supplementary(alignment_tsv, day0_bed, chr_end):
    """{read_id: [ends]} from a step-10 alignment TSV. An older TSV without supplementary_alignments
    gives the contig names as before (arm-less, unfiltered)."""
    supp = {}
    if not alignment_tsv or not os.path.exists(alignment_tsv):
        return supp
    try:
        df = pd.read_csv(alignment_tsv, sep='\t', dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:      # an end without reads (run_alignment writes a lone newline)
        return supp
    if 'supplementary_alignments' in df.columns:
        regions = end_regions(day0_bed)
        for rid, a in zip(df['read_id'], df['supplementary_alignments']):
            supp[rid] = supplementary_ends(a, regions, chr_end)
    else:
        print(f'  NOTE: {alignment_tsv} predates supplementary_alignments; supplementary contigs vote unfiltered')
        for rid, c in zip(df['read_id'], df.get('supplementary_contigs', [''] * len(df))):
            supp[rid] = [x for x in c.split(';') if x]
    return supp


def reconcile_features_v2(spacer_result, x_element_result, y_prime_result, supp_contigs, chr_end, telo_info=None):
    """v2 reconciliation: weighted votes from spacer / Y' fingerprint /
    x-element / supplementary; arm-less evidence cannot out-vote an
    arm-resolved end; deterministic tie-break; mechanism tag."""
    spacer_source = spacer_result.get('spacer_source', '')
    x_source = x_element_result.get('x_element_source', '')
    spacer_recomb = spacer_result.get('spacer_recombination', 'no_data')
    x_recomb = x_element_result.get('x_element_recombination', 'no_data')
    y_status = y_prime_result.get('y_prime_recombination_status', '')
    y_compatible = [e for e in str(y_prime_result.get('y_prime_compatible_ends', '') or '').split(',') if e]
    y_fp = y_prime_result.get('y_prime_fingerprint_source', '') or ''
    y_gained = [g for g in str(y_prime_result.get('y_prime_gained_segment', '') or '').split(',') if g]
    y_fp_len = int(y_prime_result.get('y_prime_fingerprint_len', 0) or 0)
    y_self = str(y_prime_result.get('y_prime_self_match', '')) == 'True'
    y_matches = {}
    for item in str(y_prime_result.get('y_prime_array_matches', '') or '').split(';'):
        if ':' in item:
            ce, kind = item.split(':', 1)
            y_matches[ce] = kind
    # ITS tie-break (yprime_path): when the ID-only fingerprint is not unique,
    # the (ID, ITS) path can single out the donor or show it is the end itself.
    path_donor = str(y_prime_result.get('y_prime_path_primary_donor', '') or '')
    path_len = int(y_prime_result.get('y_prime_path_primary_len', 0) or 0)
    y_from_path = False
    if not y_fp and not y_self and path_len >= 2:
        if path_donor == 'self':
            y_self = True
        elif path_donor and '|' not in path_donor:
            y_fp, y_fp_len, y_specificity = path_donor, path_len, 1.0
            y_from_path = True
    best_rank = min((MATCH_KIND_RANK[k] for k in y_matches.values()), default=None)
    y_best = sorted(ce for ce, k in y_matches.items() if best_rank is not None and MATCH_KIND_RANK[k] == best_rank)
    y_specificity = float(y_prime_result.get('y_prime_fingerprint_specificity', 0) or 0)

    supp_chr_ends = []
    for contig in supp_contigs:
        m = re.search(r'chr(\d+)([LR])?', str(contig))
        if m:
            supp_chr_ends.append(f'chr{m.group(1)}{m.group(2) or ""}')

    spacer_has_recomb = spacer_recomb in ('switch_detected', 'full_switch')
    x_has_recomb = x_recomb in ('switch_detected', 'full_switch')
    y_has_recomb = y_status not in ('No Change', '', 'no_data')
    is_loss = (y_status == "Y' Loss")
    # A changed array that is also shorter than the reference (strict prefix rule in
    # compare_y_prime_arrays): the change is called, the shortening is flagged.
    n_ref_yp = int(y_prime_result.get('y_prime_reference_count', 0) or 0)
    n_obs_yp = len([x for x in str(y_prime_result.get('y_prime_observed_array', '') or '').split(',') if x])
    y_shorter_change = y_has_recomb and not is_loss and n_obs_yp < n_ref_yp
    telo_confirmed = None if telo_info is None else bool(telo_info.get('confirmed', False))
    y_downstream = str(y_prime_result.get('y_prime_downstream_consistent', True)) != 'False'

    base_out = {'source_votes': '', 'source_tie': False, 'source_resolution': '', 'recombination_mechanism': '',
                'y_prime_donor': ''}

    if not spacer_has_recomb and not x_has_recomb and not y_has_recomb:
        return {**base_out,
                'recombination_source': '', 'recombination_detected': False, 'overall_confidence': 0.95,
                'cross_feature_consistent': True, 'cross_feature_detail': 'all_features_match_reference',
                'is_complex_event': False, 'confidence_factors': 'no_recombination',
                **_no_change_confidence(telo_confirmed)}

    # ---- votes -------------------------------------------------------------
    # A spacer / x-element switch votes with its full weight only when its own
    # confidence is meaningful; a low-confidence switch still votes (scaled)
    # but does not take precedence over the Y' fingerprint below.
    votes = _empty_votes()
    axis_source = {}       # axis -> end it voted for (arm-resolved or not)
    structural_axes = []   # axes whose switch is confident enough to name the proximal donor
    sp_conf = float(spacer_result.get('spacer_confidence', 0) or 0)
    x_conf = float(x_element_result.get('x_element_confidence', 0) or 0)
    if spacer_has_recomb and spacer_source and not _same_end(spacer_source, chr_end):
        strong = sp_conf >= STRUCTURAL_MIN_CONF
        votes[spacer_source] += VOTE_WEIGHTS['spacer'] * (1.0 if strong else max(sp_conf, 0.1))
        axis_source['spacer'] = spacer_source
        if strong:
            structural_axes.append('spacer')
    if x_has_recomb and x_source and not _same_end(x_source, chr_end):
        # An X switch always names the proximal donor. It has already passed call_x_element's
        # coverage (X_MIN_SWITCH_COVERAGE) and identity-gap (X_MIN_SWITCH_GAP_PCT) rules, and its
        # confidence is at least pident/200, so a STRUCTURAL_MIN_CONF test would only fail
        # below 40 % identity -- which no megablast hit covering half an X element has. The
        # test was therefore never false and is not applied; x_element_confidence still feeds
        # recombination_confidence and donor_confidence.
        votes[x_source] += VOTE_WEIGHTS['x_element']
        axis_source['x_element'] = x_source
        structural_axes.append('x_element')
    if supp_chr_ends:
        s = supp_chr_ends[0]
        if not _same_end(s, chr_end):
            armless = _norm_end(s)[1] is None
            votes[s] += VOTE_WEIGHTS['supplementary_armless' if armless else 'supplementary']
            axis_source['supplementary'] = s
    y_axis_weight = 0.0
    y_non_self = [ce for ce in y_best if ce != chr_end]
    # A spacer / x-element switch names the PROXIMAL donor of the subtelomere
    # (the recombination breakpoint is anchor-side of the Y' array). When such
    # a structural donor exists the Y' fingerprint does not compete for the
    # source: it is reported as y_prime_donor -- the end the Y' array itself
    # came from, which may differ when the donor's own array had changed --
    # and a disagreement marks the event as complex.
    structural_donor = bool(structural_axes)
    if y_has_recomb and not is_loss and not y_self:
        if y_fp:
            axis_source['y_prime'] = y_fp
            if not structural_donor:
                y_axis_weight = (VOTE_WEIGHTS['y_prime_fingerprint_3'] if y_fp_len >= 3 else
                             VOTE_WEIGHTS['y_prime_fingerprint_2'] if y_fp_len == 2 else
                             VOTE_WEIGHTS['y_prime_fingerprint_1'])
                votes[y_fp] += y_axis_weight
        elif 2 <= len(y_non_self) <= 3 and not structural_donor:
            for ce in y_non_self:
                votes[ce] += VOTE_WEIGHTS['y_prime_candidates'] / len(y_non_self)

    # Fold arm-less votes into an arm-resolved candidate on the same chromosome;
    # an arm-less vote on its own can never beat any arm-resolved candidate.
    resolved = {k: v for k, v in votes.items() if _norm_end(k)[1] is not None}
    unresolved = {k: v for k, v in votes.items() if _norm_end(k)[1] is None}
    for k, v in unresolved.items():
        targets = [r for r in resolved if _same_end(r, k)]
        if targets:
            resolved[targets[0]] += v
    pool = resolved if resolved else unresolved
    source_resolution = 'arm' if resolved else ('chromosome' if unresolved else '')

    # A gained array that this end's own array explains (tandem amplification)
    # with no spacer / x-element switch is attributed to the end itself; a lone
    # supplementary alignment of Y' sequence elsewhere is not a donor call.
    if y_self and not spacer_has_recomb and not x_has_recomb:
        pool = {chr_end: 1.0}
        source_resolution = 'self'

    if not pool and not y_has_recomb:
        return {**base_out,
                'recombination_source': '', 'recombination_detected': False, 'overall_confidence': 0.90,
                'cross_feature_consistent': True, 'cross_feature_detail': 'feature_signals_match_self',
                'is_complex_event': False, 'confidence_factors': 'self_source_only',
                **_no_change_confidence(telo_confirmed)}

    # ---- best source + tie-break -------------------------------------------
    best_source, tie = 'ambiguous', False
    if pool:
        top = max(pool.values())
        leaders = [k for k, v in pool.items() if abs(v - top) < 1e-9]
        if len(leaders) == 1:
            best_source = leaders[0]
        else:
            tie = True
            best_source = leaders[0]
            for axis in AXIS_PRIORITY:
                src = axis_source.get(axis)
                if src and any(_same_end(src, L) for L in leaders):
                    best_source = next(L for L in leaders if _same_end(src, L))
                    break
        # an arm-less winner for which the Y' candidates single out an arm
        if _norm_end(best_source)[1] is None:
            arms = [ce for ce in y_compatible if _same_end(ce, best_source)]
            if len(arms) == 1:
                best_source = arms[0]
                source_resolution = 'arm_via_y_prime_candidates'

    # ---- agreement / complexity --------------------------------------------
    # Only the primary axes (spacer, x-element, Y' fingerprint) can disagree
    # with each other; a supplementary alignment of Y'-containing sequence to
    # some other chromosome votes but never makes an event "complex".
    axis_ends = [s for axis, s in axis_source.items() if axis != 'supplementary']
    distinct = []
    for s in axis_ends:
        if not any(_same_end(s, d) for d in distinct):
            distinct.append(s)
    all_agree = len(distinct) <= 1
    y_supports = (best_source != 'ambiguous') and (
        any(_same_end(best_source, ce) for ce in y_compatible) or
        any(_same_end(best_source, ce) for ce in y_matches))

    feature_confidences = []
    if spacer_has_recomb:
        feature_confidences.append(spacer_result.get('spacer_confidence', 0))
    if x_has_recomb:
        feature_confidences.append(x_element_result.get('x_element_confidence', 0))
    if feature_confidences:
        base_confidence = max(feature_confidences)
    elif y_fp and y_axis_weight > 0:
        base_confidence = DISTINCTIVENESS['y_prime'] * y_specificity * min(1.0, y_fp_len / 3.0)
        base_confidence = max(base_confidence, 0.3)
    else:
        base_confidence = 0.3

    if all_agree:
        complexity_factor = 1.1 if y_supports else 1.0
    elif len(distinct) == 2:
        complexity_factor = PARTIAL_AGREEMENT_FACTOR
    else:
        complexity_factor = COMPLEXITY_PENALTY
    overall_confidence = min(1.0, base_confidence * complexity_factor)

    # ---- Loss confirmation (C8) ---------------------------------------------
    qc = []
    if is_loss and telo_info is not None:
        if not telo_info.get('confirmed', False):
            overall_confidence *= LOSS_UNCONFIRMED_FACTOR
            qc.append('loss_unconfirmed_end')

    if y_shorter_change:
        qc.append('array_shorter_than_reference')

    # ---- mechanism ----------------------------------------------------------
    # A spacer / x-element switch outranks a Loss: the read carries another end's
    # subtelomere, whatever its Y' count.
    if spacer_has_recomb or x_has_recomb:
        mechanism = 'subtelomere_switch'
    elif is_loss:
        if telo_info is None:
            mechanism = 'array_contraction'
        else:
            mechanism = 'array_contraction' if telo_info.get('confirmed', False) else 'array_contraction_unconfirmed'
    elif y_has_recomb:
        if y_self:
            # fewer copies than the reference: rearranged, not amplified
            mechanism = 'array_rearrangement_same_end' if y_shorter_change else 'tandem_amplification_same_end'
        elif y_fp:
            mechanism = 'donor_transfer'
        elif len(y_non_self) >= 2:
            mechanism = f'donor_transfer_candidates:{len(y_non_self)}'
        elif len(y_gained) == 1:
            mechanism = 'single_y_prime_change'
        else:
            mechanism = 'unmatched_array'
    else:
        mechanism = ''

    # ---- confidence v3: two scores, see recombination_confidence / donor_confidence ------
    rc, rc_basis = recombination_confidence(
        True, spacer_has_recomb, sp_conf, x_has_recomb, x_conf,
        y_status, len(y_gained), y_downstream, telo_confirmed)
    # every axis that pointed at SOME end, with the strength of that evidence. Unlike the
    # vote above, the Y' fingerprint is counted even when a spacer / x-element switch fired.
    axis_evidence = []
    if 'spacer' in axis_source:
        axis_evidence.append(('spacer', axis_source['spacer'], spacer_switch_strength(sp_conf)))
    if 'x_element' in axis_source:
        axis_evidence.append(('x_element', axis_source['x_element'],
                              max(0.0, min(1.0, x_conf)) * DONOR_EVIDENCE['x_element_scale']))
    # Supplementary alignments still vote (above) but are not donor EVIDENCE here: subtelomeric
    # sequence is shared across ends, so even a uniquely placed split alignment says less about
    # the donor than the read's own spacer / X / Y' axes. (Until October 2026 they were also
    # arm-less, so a hit to the read's own chromosome never counted and 7172 chr11L -> chr11R
    # could not earn supplementary support; supplementary_ends now resolves the arm.)
    if y_has_recomb and not is_loss:
        if y_self:
            n_self = max(y_fp_len, len(y_gained), 1)
            axis_evidence.append(('y_prime', chr_end, min(1.0, n_self / 3.0)))
        elif y_fp:
            spec = 1.0 if y_from_path else y_specificity
            its_chk = int(y_prime_result.get('y_prime_path_its_checked', 0) or 0)
            its_ok = int(y_prime_result.get('y_prime_path_its_verified', 0) or 0)
            its_factor = 1.0 if its_chk == 0 else 0.75 + 0.25 * its_ok / its_chk
            # how much of the gained array the named donor explains: a donor piece of 4 copies
            # in a 5-copy gain leaves one copy from somewhere else
            coverage = min(1.0, y_fp_len / max(1, len(y_gained)))
            axis_evidence.append(('y_prime', y_fp, spec * min(1.0, y_fp_len / 3.0) * its_factor
                                  * (0.5 + 0.5 * coverage)))
        elif 2 <= len(y_non_self) <= 3:
            for ce in y_non_self:
                axis_evidence.append(('y_prime', ce, 1.0 / len(y_non_self)))
    dc, dc_basis = donor_confidence(best_source, pool, axis_evidence)

    detail_parts = [f'{axis}={src}' for axis, src in axis_source.items()]
    if y_compatible:
        detail_parts.append(f'y_prime_compatible={",".join(y_compatible[:5])}')
    if y_matches:
        detail_parts.append('y_prime_array_matches=' + ','.join(f'{ce}:{k}' for ce, k in sorted(y_matches.items())))
    if y_has_recomb:
        detail_parts.append(f'y_prime_status={y_status}')
    if y_prime_result.get('y_prime_path'):
        detail_parts.append(f"y_prime_path={y_prime_result['y_prime_path']}")

    return {
        'recombination_source': best_source,
        'recombination_detected': True,
        'overall_confidence': round(overall_confidence, 4),
        'cross_feature_consistent': all_agree,
        'cross_feature_detail': '; '.join(detail_parts),
        'is_complex_event': (not all_agree) and len(distinct) > 1,
        'confidence_factors': f'base={base_confidence:.2f}, complexity={complexity_factor:.2f}',
        'source_votes': ';'.join(f'{k}={v:.2f}' for k, v in sorted(votes.items(), key=lambda kv: -kv[1])),
        'source_tie': tie,
        'source_resolution': source_resolution,
        'recombination_mechanism': mechanism,
        'y_prime_donor': y_fp if (y_has_recomb and not is_loss and not y_self) else '',
        'recombination_confidence': rc,
        'donor_confidence': dc,
        'confidence_basis': f'call[{rc_basis}] donor[{dc_basis}]',
        'qc_flags_extra': ';'.join(qc),
    }


def reconcile_features_legacy(spacer_result, x_element_result, y_prime_result, supp_contigs, chr_end):
    """Pre-v2 reconciliation, kept verbatim for --attribution-mode legacy."""
    spacer_source = spacer_result.get('spacer_source', '')
    x_source = x_element_result.get('x_element_source', '')
    spacer_recomb = spacer_result.get('spacer_recombination', 'no_data')
    x_recomb = x_element_result.get('x_element_recombination', 'no_data')
    y_status = y_prime_result.get('y_prime_recombination_status', '')
    y_compatible = [e for e in y_prime_result.get('y_prime_compatible_ends', '').split(',') if e]

    # Parse supplementary contigs
    supp_chr_ends = []
    for contig in supp_contigs:
        m = re.search(r'chr(\d+)', contig)
        if m:
            supp_chr_ends.append(f'chr{m.group(1)}')

    spacer_has_recomb = spacer_recomb in ('switch_detected', 'full_switch')
    x_has_recomb = x_recomb in ('switch_detected', 'full_switch')
    y_has_recomb = y_status not in ('No Change', '', 'no_data')

    if not spacer_has_recomb and not x_has_recomb and not y_has_recomb:
        return {
            'recombination_source': '',
            'recombination_detected': False,
            'overall_confidence': 0.95,
            'cross_feature_consistent': True,
            'cross_feature_detail': 'all_features_match_reference',
            'is_complex_event': False,
            'confidence_factors': 'no_recombination',
        }

    # Collect source candidates (only non-self sources count)
    sources = {}
    if spacer_has_recomb and spacer_source and spacer_source != chr_end:
        sources['spacer'] = spacer_source
    if x_has_recomb and x_source and x_source != chr_end:
        sources['x_element'] = x_source
    if supp_chr_ends:
        sources['supplementary'] = supp_chr_ends[0]

    # If all "recombination" signals point back to self, there is no
    # actual recombination — the chunk analysis found noise, not a switch.
    if not sources and not y_has_recomb:
        return {
            'recombination_source': '',
            'recombination_detected': False,
            'overall_confidence': 0.90,
            'cross_feature_consistent': True,
            'cross_feature_detail': 'feature_signals_match_self',
            'is_complex_event': False,
            'confidence_factors': 'self_source_only',
        }

    unique_sources = set(sources.values())
    all_agree = len(unique_sources) <= 1

    # Y prime support check
    y_supports = False
    if unique_sources and y_compatible:
        for src in unique_sources:
            if any(src in ce for ce in y_compatible):
                y_supports = True
                break

    # Detail string
    detail_parts = []
    for feat, src in sources.items():
        detail_parts.append(f'{feat}={src}')
    if y_compatible:
        detail_parts.append(f'y_prime_compatible={",".join(y_compatible[:5])}')
    if y_has_recomb:
        detail_parts.append(f'y_prime_status={y_status}')

    # Confidence scoring
    feature_confidences = []
    if spacer_has_recomb:
        feature_confidences.append(spacer_result.get('spacer_confidence', 0))
    if x_has_recomb:
        feature_confidences.append(x_element_result.get('x_element_confidence', 0))

    base_confidence = max(feature_confidences) if feature_confidences else 0.3

    if all_agree:
        complexity_factor = 1.1 if y_supports else 1.0
    elif len(unique_sources) == 2:
        complexity_factor = PARTIAL_AGREEMENT_FACTOR
    else:
        complexity_factor = COMPLEXITY_PENALTY

    overall_confidence = min(1.0, base_confidence * complexity_factor)

    # Best source
    if unique_sources:
        from collections import Counter
        source_votes = Counter(sources.values())
        best_source = source_votes.most_common(1)[0][0]
    else:
        best_source = 'ambiguous'

    is_complex = not all_agree and len(unique_sources) > 1

    return {
        'recombination_source': best_source,
        'recombination_detected': True,
        'overall_confidence': round(overall_confidence, 4),
        'cross_feature_consistent': all_agree,
        'cross_feature_detail': '; '.join(detail_parts),
        'is_complex_event': is_complex,
        'confidence_factors': f'base={base_confidence:.2f}, complexity={complexity_factor:.2f}',
    }

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def load_telo_probe(telo_tsv, probe_tsv):
    """Per-read telomere-end confirmation + Y' probe count (C8).
    Returns {read_id: {'confirmed': bool, 'evidence': str, 'repeat_length': float,
    'probe_count': float}} or None. Here 'confirmed' is the adapter test alone (evidence
    'adapter'); apply_end_confirmation later adds reads confirmed by concordant read ends."""
    if not telo_tsv or not os.path.exists(telo_tsv):
        return None
    info = {}
    t = pd.read_csv(telo_tsv, sep='\t')
    if len(t.columns) and str(t.columns[0]).startswith('Unnamed'):
        t = t.drop(columns=t.columns[0])
    rl = pd.to_numeric(t['repeat_length'], errors='coerce')
    conf = (t['Adapter_After_Telomere'].astype(str) == 'True') & (rl >= TELO_CONFIRMED_MIN_REPEAT)
    for rid, c, r in zip(t['read_id'], conf, rl):
        info[rid] = {'confirmed': bool(c), 'evidence': 'adapter' if c else '',
                     'repeat_length': (float(r) if pd.notna(r) else -1), 'probe_count': -1}
    if probe_tsv and os.path.exists(probe_tsv):
        p = pd.read_csv(probe_tsv, sep='\t')
        for rid, pc in zip(p['read_id'], pd.to_numeric(p['y_prime_probe_count'], errors='coerce')):
            info.setdefault(rid, {'confirmed': False, 'evidence': '', 'repeat_length': -1, 'probe_count': -1})
            info[rid]['probe_count'] = float(pc) if pd.notna(pc) else -1
    return info


TELOMERE_EDGE_SEARCH_BP = 200   # the analysed read keeps its adapter (~40 bp) after the telomere


def telomere_edge(read_seq, telo_side):
    """Read coordinate where the telomere repeat begins on its anchor side (the tract the pipeline
    measures, fine_telomere_trimming.trim_for_telomere_repeat, allowed to start up to
    TELOMERE_EDGE_SEARCH_BP from the read end), or None when no tract is found."""
    from fine_telomere_trimming import trim_for_telomere_repeat
    if not read_seq:
        return None
    rtype = 'AC' if telo_side == 'beginning' else 'TG'
    res = trim_for_telomere_repeat(read_seq, rtype, maximum_distance_for_seed_start=TELOMERE_EDGE_SEARCH_BP)
    if res is None:
        return None
    _, length, _, distance = res
    return distance + length if telo_side == 'beginning' else len(read_seq) - distance - length


def telomere_start_offset(telo_side, read_len, anchor_start, anchor_end, repeat_length, edge=None):
    """bp from the anchor's telomere-side edge to where the read's telomere repeat starts,
    or None when the anchor position is unknown. Reads that end at the same chromosome end
    give the same value to within a few tens of bp, whatever their telomere length.

    edge (telomere_edge on the analysed read) gives it directly. Without it the offset is the read
    length past the anchor minus repeat_length, and the analysed read is the raw read cut at the
    anchor while repeat_length is measured after porechop: whatever follows the telomere (an
    adapter, ~40 bp) is counted as subtelomere, so reads with and without an adapter differ by
    that much within the CONCORDANT_WINDOW."""
    try:
        anchor_start, anchor_end, read_len = int(anchor_start), int(anchor_end), int(read_len)
    except (TypeError, ValueError):
        return None
    if anchor_start < 0 or anchor_end < 0:
        return None
    if edge is not None:
        return float(anchor_start - edge if telo_side == 'beginning' else edge - anchor_end)
    offset = anchor_start if telo_side == 'beginning' else read_len - anchor_end
    return offset - max(float(repeat_length), 0.0)


def concordant_end_confirmation(reads, window=CONCORDANT_WINDOW, min_reads=CONCORDANT_MIN_READS,
                                dominant_ratio=CONCORDANT_DOMINANT_RATIO):
    """Which reads of ONE chromosome end demonstrably reach the telomere.

    reads: [{'read_id', 'array' (tuple of Y' IDs), 'telomere_start' (telomere_start_offset or
    None), 'repeat_length', 'adapter' (bool: adapter found after the telomere)}].
    Returns {read_id: 'adapter' | 'concordant_ends' | ''}.

    The adapter test is strong but insensitive: the adapter is often not called, and on 7372
    only about 30 % of reads carry it. Reads that end in telomere repeat also confirm each
    other: at least `min_reads` reads with the same Y' array whose telomere starts within
    `window` bp are complete copies of one chromosome end. Random breakage does not stop
    several reads at the same base.

    The one way that can be fooled: the ITS between tandem Y' copies is TG repeat too, so reads
    broken inside the same ITS end in "telomere" at the same place. Such reads would carry a
    prefix of an array that most reads continue past. So where reads that continue past this
    point outnumber the cluster `dominant_ratio` to one, the cluster also needs one
    adapter-confirmed member."""
    evidence = {r['read_id']: ('adapter' if r['adapter'] else '') for r in reads}
    groups = {}
    for r in reads:
        if r['telomere_start'] is not None and r['repeat_length'] >= TELO_CONFIRMED_MIN_REPEAT:
            groups.setdefault(tuple(r['array']), []).append(r)
    for arr, group in groups.items():
        continuing = sum(1 for r in reads if len(r['array']) > len(arr) and tuple(r['array'][:len(arr)]) == arr)
        for r in group:
            if evidence[r['read_id']]:
                continue
            cluster = [q for q in group if abs(q['telomere_start'] - r['telomere_start']) <= window]
            if len(cluster) < min_reads:
                continue
            if continuing >= dominant_ratio * len(cluster) and not any(q['adapter'] for q in cluster):
                continue
            evidence[r['read_id']] = 'concordant_ends'
    return evidence


def apply_end_confirmation(telo_info, reads):
    """Update telo_info in place with concordant_end_confirmation over `reads` (one end).
    reads: [(read_id, telo_side, read_len, anchor_start, anchor_end, y_prime_array_string[, edge])],
    edge = telomere_edge of the analysed read (None or absent: estimated, see telomere_start_offset)."""
    if telo_info is None:
        return 0
    rows = []
    for rid, telo_side, read_len, a0, a1, arr, *rest in reads:
        ti = telo_info.get(rid)
        if ti is None:
            continue
        edge = rest[0] if rest else None
        rows.append({'read_id': rid, 'adapter': ti['evidence'] == 'adapter',
                     'repeat_length': ti['repeat_length'],
                     'array': tuple(x for x in str(arr or '').split(',') if x),
                     'telomere_start': telomere_start_offset(telo_side, read_len, a0, a1, ti['repeat_length'], edge)})
    n = 0
    for rid, ev in concordant_end_confirmation(rows).items():
        telo_info[rid]['evidence'] = ev
        telo_info[rid]['confirmed'] = bool(ev)
        n += ev == 'concordant_ends'
    return n


def y_prime_tail_bp(telo_side, read_len, yp_start, yp_end):
    """bp between the Y' region and the telomere-side end of the read (-1 if no Y')."""
    if yp_start is None or yp_start < 0:
        return -1
    return int(yp_start) if telo_side == 'beginning' else int(read_len - yp_end)


def c8_columns(read_id, telo_info, telo_side, read_len, y_result):
    ti = (telo_info or {}).get(read_id) if telo_info is not None else None
    return {
        'telomere_end_confirmed': (ti['confirmed'] if ti else ''),
        'telomere_end_evidence': (ti.get('evidence', '') if ti else ''),
        'telomere_repeat_length': (ti['repeat_length'] if ti else -1),
        'y_prime_probe_count': (ti['probe_count'] if ti else -1),
        'y_prime_tail_bp': y_prime_tail_bp(telo_side, read_len, y_result.get('y_prime_start', -1), y_result.get('y_prime_end', -1)),
    }


def check_reference_library(ref_y_primes, chr_end, strict):
    if UNRESOLVED_REFERENCE_YPRIMES:
        msg = (f"WARNING: {len(UNRESOLVED_REFERENCE_YPRIMES)} reference Y' feature(s) at {chr_end} "
               f"could not be resolved in the Y' library: {','.join(UNRESOLVED_REFERENCE_YPRIMES)}. "
               f"The BED and the library disagree (wrong --y-prime-lib?).")
        print(msg, file=sys.stderr)
        if strict:
            print('ERROR: aborting (--strict-lib). Pass --no-strict-lib to run anyway.', file=sys.stderr)
            sys.exit(2)


def reprocess_tsv(args):
    """Re-derive the Y' calls + reconciliation from an existing features TSV. Each read's Y' hits
    are rebuilt from y_prime_positions / y_prime_entries and go through analyze_y_primes as on the
    RepeatMasker path."""
    print(f'  Reprocessing {args.reprocess_tsv} (mode={ATTRIBUTION_MODE})')
    features = load_bed_features(args.day0_bed, args.chr_end)
    name_to_info = build_y_prime_info(args.y_prime_lib)
    Y_PRIME_LENGTHS.update(load_y_prime_lengths(args.y_prime_lib))
    supp_info = (load_supplementary(args.alignment_tsv, args.day0_bed, args.chr_end)
                 if args.alignment_tsv and os.path.exists(args.alignment_tsv) else None)
    ref_y_primes = get_reference_y_prime_order(features, name_to_info)
    check_reference_library(ref_y_primes, args.chr_end, args.strict_lib)
    ref_arrays = build_reference_arrays(name_to_info)
    ref_tokens = build_reference_tokens(args.day0_bed, name_to_info)
    telo_info = load_telo_probe(args.telo_tsv, args.probe_tsv)
    # The spacer / X columns are copied from the input, so an end without its own library
    # entry (no X / spacer rows in the day-0 BED) is re-marked here rather than trusted.
    x_in_library, spacer_in_library = axes_in_day0_labels(features)
    end_qc_flags = ([] if x_in_library else ['x_not_in_day0_library']) + \
                   ([] if spacer_in_library else ['spacer_not_in_day0_library'])
    if end_qc_flags:
        print(f'  WARNING: {args.chr_end}: {", ".join(end_qc_flags)}; those axes are reported as '
              f'{AXIS_NOT_IN_LIBRARY}.', file=sys.stderr)

    if not os.path.exists(args.reprocess_tsv) or os.path.getsize(args.reprocess_tsv) == 0:
        write_results_tsv([], args.output_tsv)
        return
    try:
        df = pd.read_csv(args.reprocess_tsv, sep='\t')
    except pd.errors.EmptyDataError:
        write_results_tsv([], args.output_tsv)
        return
    if df.empty:
        write_results_tsv([], args.output_tsv)
        return

    in_rows = [{k: (v if not (isinstance(v, float) and pd.isna(v)) else '') for k, v in r.items()}
               for _, r in df.iterrows()]
    # Y' arrays first: telomere-end confirmation compares reads with each other (as in main)
    y_new = {row['read_id']: analyze_y_primes(row['read_id'], y_prime_hits_from_row(row, name_to_info),
                                              row.get('telo_side', 'end') or 'end', ref_y_primes, name_to_info,
                                              ref_arrays, args.chr_end, ref_tokens)
             for row in in_rows}
    # The telomere edge needs the read sequences; without --reads-fasta it is estimated as before.
    seqs = load_reads(args.reads_fasta)[0] if args.reads_fasta and os.path.exists(args.reads_fasta) else {}
    n_conc = apply_end_confirmation(telo_info, [
        (row['read_id'], row.get('telo_side', 'end'), row.get('read_length', 0), row.get('anchor_start', -1),
         row.get('anchor_end', -1), y_new[row['read_id']]['y_prime_observed_array'],
         telomere_edge(seqs[row['read_id']], row.get('telo_side', 'end')) if row['read_id'] in seqs else None)
        for row in in_rows])
    if telo_info is not None:
        print(f'  Telomere end confirmed by concordant read ends: {n_conc} more reads')

    rows = []
    for row in in_rows:
        spacer_result = {k: row[k] for k in row if k.startswith('spacer_')}
        x_result = {k: row[k] for k in row if k.startswith('x_element_')}
        if not spacer_in_library:
            spacer_result = mark_axis_not_in_library(spacer_result, 'spacer')
        if not x_in_library:
            x_result = mark_axis_not_in_library(x_result, 'x_element')
        row.update(spacer_result)
        row.update(x_result)
        y_result = {k: row[k] for k in row if k.startswith('y_prime_')}
        y_result.update(y_new[row['read_id']])
        y_qc = y_result.pop('_qc_flags', '')
        if supp_info is not None:
            supp = supp_info.get(row['read_id'], [])
        else:
            # without the alignment TSV the supplementary evidence is only the 'supplementary=chrN'
            # left in the detail string
            supp = re.findall(r'supplementary=(chr\d+[LR]?)', str(row.get('cross_feature_detail', '') or ''))
        telo_side = row.get('telo_side', 'end')
        read_len = int(row.get('read_length', 0) or 0)
        rid = row['read_id']
        ti = (telo_info or {}).get(rid) if telo_info is not None else None
        rec = reconcile_features(spacer_result, x_result, y_result, supp, args.chr_end, ti)
        extra_qc = rec.pop('qc_flags_extra', '')
        row.update(y_result)
        row.update(rec)
        row.update(c8_columns(rid, telo_info, telo_side, read_len, y_result))
        row['qc_flags'] = merge_qc_flags(row.get('qc_flags', ''), extra_qc, y_qc, *end_qc_flags)
        rows.append(row)
    os.makedirs(os.path.dirname(args.output_tsv) or '.', exist_ok=True)
    write_results_tsv(rows, args.output_tsv)
    from collections import Counter
    c = Counter(r['recombination_source'] for r in rows if r['recombination_detected'])
    print(f'  Output: {args.output_tsv} ({len(rows)} reads); top sources: {c.most_common(5)}')


def main():
    global ATTRIBUTION_MODE, Y_PRIME_ID_LEVEL
    args = parse_args()
    ATTRIBUTION_MODE = args.attribution_mode
    Y_PRIME_ID_LEVEL = args.y_prime_id_level
    print(f'analyze_features.py -- chr_end={args.chr_end} (attribution_mode={ATTRIBUTION_MODE})')

    if args.reprocess_tsv:
        reprocess_tsv(args)
        return

    for path in [args.reads_fasta, args.day0_bed, args.y_prime_lib]:
        if not os.path.exists(path):
            print(f'ERROR: missing input: {path}', file=sys.stderr)
            sys.exit(1)

    # Load reads
    print('  Loading reads...')
    read_seqs, read_headers = load_reads(args.reads_fasta)
    n_reads = len(read_seqs)
    print(f'  {n_reads} reads loaded')

    if n_reads < args.min_reads_per_chr_end:
        print_coverage_diagnostic(args.chr_end, n_reads, args.min_reads_per_chr_end, args.reads_fasta)
        write_results_tsv([], args.output_tsv)
        write_skipped_sidecar(args.output_tsv, args.chr_end, n_reads, args.min_reads_per_chr_end)
        return

    # This end is analysed: a .skipped sidecar left by an earlier low-coverage run would make
    # the aggregator report it as skipped regardless of these results.
    stale_sidecar = args.output_tsv + '.skipped'
    if os.path.exists(stale_sidecar):
        os.remove(stale_sidecar)

    if n_reads == 0:
        # Only reachable when --min-reads-per-chr-end is 0 (explicit override).
        print('  No reads -- writing empty output')
        write_results_tsv([], args.output_tsv)
        return

    # Load BED features and Y prime info
    features = load_bed_features(args.day0_bed, args.chr_end)
    name_to_info = build_y_prime_info(args.y_prime_lib)
    Y_PRIME_LENGTHS.update(load_y_prime_lengths(args.y_prime_lib))
    ref_y_primes = get_reference_y_prime_order(features, name_to_info)
    print(f'  BED: {len(features)} features, {len(ref_y_primes)} Y primes for {args.chr_end}')
    check_reference_library(ref_y_primes, args.chr_end, args.strict_lib)
    ref_arrays = build_reference_arrays(name_to_info)
    ref_tokens = build_reference_tokens(args.day0_bed, name_to_info)
    print(f"  (ID, ITS) reference tokens for {len(ref_tokens)} ends")
    telo_info = load_telo_probe(args.telo_tsv, args.probe_tsv)
    if telo_info is not None:
        print(f'  Telomere/probe info loaded for {len(telo_info)} reads')

    # Load supplementary alignment info from step 10
    supp_info = load_supplementary(args.alignment_tsv, args.day0_bed, args.chr_end)

    # Load clustered x-element library metadata once (cheap)
    x_cluster_info = build_x_element_info(args.x_element_lib)
    expected_x_id = expected_x_cluster_id(x_cluster_info, args.chr_end)
    if x_cluster_info:
        print(f'  X-element library: {len(x_cluster_info)} clusters; '
              f'expected cluster for {args.chr_end}: '
              f"{expected_x_id or '(chr_end not found in library)'}")
    else:
        print('  No x-element library found -- x-element analysis disabled')
    end_qc_flags = []
    if not expected_x_id:
        end_qc_flags.append('x_not_in_day0_library')
        print(f'  WARNING: {args.chr_end} has no X element in the day-0 library; its X axis is reported '
              f'as {AXIS_NOT_IN_LIBRARY} (no X call) for every read.', file=sys.stderr)

    with tempfile.TemporaryDirectory() as tmp_dir:
        # === Batch preprocessing ===
        print('  Chunking reads...')
        all_chunks = chunk_reads(read_seqs)
        print(f'  {len(all_chunks)} chunks from {n_reads} reads')

        # Build combined spacer library from directory (still chunked — spacers are long)
        spacer_lib = build_combined_library(args.spacer_lib_dir, tmp_dir, 'spacer')
        spacer_in_library = args.chr_end in library_chr_ends(spacer_lib)
        if not spacer_in_library:
            end_qc_flags.append('spacer_not_in_day0_library')
            print(f'  WARNING: {args.chr_end} has no spacer in the day-0 library; its spacer axis is '
                  f'reported as {AXIS_NOT_IN_LIBRARY} (no spacer call) for every read.', file=sys.stderr)

        # 1. Spacer chunk BLAST
        spacer_hits = {}
        if spacer_lib and spacer_in_library:
            print('  BLASTing chunks against spacer library...')
            spacer_blast = batch_blast_chunks(all_chunks, spacer_lib, tmp_dir, 'spacer')
            spacer_hits = parse_chunk_results(spacer_blast, expected_chr_end=args.chr_end)
            print(f'  Spacer: {len(spacer_blast)} hits, {len(spacer_hits)} reads with matches')
        elif spacer_lib:
            print(f'  {args.chr_end} not in the spacer library -- skipping spacer analysis')
        else:
            print('  No spacer library found -- skipping spacer analysis')

        # 2. X element whole-region BLAST against the clustered library.
        #    Chunking was removed here: x-elements are short (~700bp) so a 250bp
        #    chunk scheme is noisy; the clustered library already handles
        #    chr_ends with indistinguishable x-elements.
        print('  BLASTing whole reads against clustered x-element library...')
        x_results_by_read = analyze_x_element_whole_region(
            read_seqs, args.x_element_lib, args.chr_end,
            x_cluster_info, expected_x_id, tmp_dir, threads=args.threads)
        if not expected_x_id:
            x_results_by_read = {rid: mark_axis_not_in_library(r, 'x_element')
                                 for rid, r in x_results_by_read.items()}
        n_x_hits = sum(1 for r in x_results_by_read.values() if r.get('x_element_best_identity', 0))
        print(f'  X element: {n_x_hits} reads with hits')

        # 3. Y prime RepeatMasker
        print('  Running RepeatMasker on reads against Y prime library...')
        y_prime_hits = repeatmasker_y_primes(read_seqs, args.y_prime_lib, tmp_dir, threads=args.threads)
        n_with_yp = sum(1 for hits in y_prime_hits.values() if hits)
        print(f'  Y prime: {n_with_yp} reads with hits')

    # Load reference spacer for quick check
    ref_spacer_seq = ''
    if args.day0_ref and os.path.exists(args.day0_ref):
        ref_spacer_seq = load_reference_spacer(features, args.day0_ref)
        if ref_spacer_seq:
            print(f'  Reference spacer loaded: {len(ref_spacer_seq)}bp')
        else:
            print('  No spacer feature in BED -- quick check disabled')
    else:
        print('  No day0 reference provided -- spacer quick check disabled')

    # Load anchor positions from anchor BLAST TSV
    anchor_info = {}  # read_id -> {'anchor_start': int, 'anchor_end': int} on chopped read
    if args.anchor_tsv and os.path.exists(args.anchor_tsv):
        df_anchor = pd.read_csv(args.anchor_tsv, sep='\t')
        for _, arow in df_anchor.iterrows():
            rid = arow['read_id']
            anchor_len = int(arow['match_end_on_read']) - int(arow['match_start_on_read']) + 1
            wanted = arow['wanted_section_of_read']
            if wanted == 'after_match_end_on_read':
                # telo_side=end: chopped = original[match_start:], anchor at start
                anchor_info[rid] = {'anchor_start': 0, 'anchor_end': anchor_len}
            elif wanted == 'before_match_start_on_read':
                # telo_side=beginning: chopped = original[:match_end], anchor at end
                chopped_len = int(arow['match_end_on_read']) - 1
                anchor_info[rid] = {'anchor_start': chopped_len - anchor_len, 'anchor_end': chopped_len}
        print(f'  Loaded anchor positions for {len(anchor_info)} reads')
    else:
        print('  No anchor TSV provided -- anchor positions unavailable')

    # === Y' arrays first: telomere-end confirmation compares reads with each other ===
    telo_sides, y_results = {}, {}
    for read_id in read_seqs:
        telo_sides[read_id] = telo_side_from_header(read_headers.get(read_id, ''), args.chr_end)
        y_results[read_id] = analyze_y_primes(read_id, y_prime_hits.get(read_id, []), telo_sides[read_id],
                                              ref_y_primes, name_to_info, ref_arrays, args.chr_end, ref_tokens)
    n_conc = apply_end_confirmation(telo_info, [
        (rid, telo_sides[rid], len(read_seqs[rid]), anchor_info.get(rid, {}).get('anchor_start', -1),
         anchor_info.get(rid, {}).get('anchor_end', -1), y_results[rid].get('y_prime_observed_array', ''),
         telomere_edge(read_seqs[rid], telo_sides[rid]))
        for rid in read_seqs])
    if telo_info is not None:
        print(f'  Telomere end confirmed by concordant read ends: {n_conc} more reads')

    # === Per-read analysis ===
    print('  Analyzing features per read...')
    rows = []
    n_quick_check_passed = 0
    for read_id in read_seqs:
        telo_side = telo_sides[read_id]

        # Spacer quick check: exact substring match
        quick_check_skipped = False
        if not spacer_in_library:
            spacer_result = not_in_library_spacer_result()
        elif ref_spacer_seq and spacer_quick_check(read_seqs[read_id], ref_spacer_seq):
            quick_check_skipped = True
            n_quick_check_passed += 1
            spacer_result = {
                'spacer_start': -1,
                'spacer_end': -1,
                'spacer_size': 0,
                'spacer_source': args.chr_end,
                'spacer_switch_pos': -1,
                'spacer_best_identity': 100.0,
                'spacer_second_best_identity': 0.0,
                'spacer_confidence': 0.95,
                'spacer_recombination': 'no_change',
                'spacer_plurality_source': args.chr_end,
                'spacer_quick_check_skipped': True,
            }
        else:
            spacer_result = None   # filled below once the spacer interval is known
        x_result = x_results_by_read.get(read_id) or _empty_x_result(args.chr_end)
        if not expected_x_id:
            x_result = mark_axis_not_in_library(x_result, 'x_element')
        y_result = y_results[read_id]
        y_qc = y_result.pop('_qc_flags', '')

        # Spacer chunk walk. The "spacer" library is made of 50 kb subtelomere
        # sections that also contain Y' sequence, and the read was chunked end
        # to end, so in legacy mode chunks from the Y' array were BLASTed as if
        # they were spacer and produced spurious "spacer switches" to the
        # tandem-array ends (chr12R, chr4R, chr14L). v2 restricts the walk to
        # the read's spacer interval (anchor -> x element / Y' start).
        if spacer_result is None:
            hits_for_walk = spacer_hits.get(read_id, [])
            if ATTRIBUTION_MODE == 'v2':
                _a = anchor_info.get(read_id, {})
                _s, _e = spacer_interval(telo_side, len(read_seqs[read_id]),
                                         _a.get('anchor_start', -1), _a.get('anchor_end', -1),
                                         x_result.get('x_element_start', -1), x_result.get('x_element_end', -1),
                                         y_result.get('y_prime_start', -1), y_result.get('y_prime_end', -1))
                hits_for_walk = chunks_in_interval(hits_for_walk, _s, _e)
            spacer_result = analyze_chunks(read_id, hits_for_walk, args.chr_end, 'spacer')
            spacer_result['spacer_quick_check_skipped'] = False

        ti = (telo_info or {}).get(read_id) if telo_info is not None else None
        reconciliation = reconcile_features(
            spacer_result, x_result, y_result, supp_info.get(read_id, []), args.chr_end, ti)
        extra_qc = reconciliation.pop('qc_flags_extra', '')

        # Anchor position from anchor BLAST
        read_len = len(read_seqs[read_id])
        a_info = anchor_info.get(read_id, {})
        anchor_start = a_info.get('anchor_start', -1)
        anchor_end = a_info.get('anchor_end', -1)

        # Spacer position: derived from anchor end to x_element start (or y_prime start)
        x_start = x_result.get('x_element_start', -1)
        x_end = x_result.get('x_element_end', -1)
        yp_start = y_result.get('y_prime_start', -1)
        yp_end = y_result.get('y_prime_end', -1)
        sp_start, sp_end = spacer_interval(telo_side, read_len, anchor_start, anchor_end, x_start, x_end, yp_start, yp_end)
        spacer_result['spacer_start'] = sp_start
        spacer_result['spacer_end'] = sp_end
        spacer_result['spacer_size'] = max(0, sp_end - sp_start)

        row = {
            'read_id': read_id,
            'chr_end': args.chr_end,
            'read_length': read_len,
            'telo_side': telo_side,
            'anchor_start': anchor_start,
            'anchor_end': anchor_end,
        }
        row.update(spacer_result)
        row.update(x_result)
        row.update(y_result)
        row.update(reconciliation)
        row.update(c8_columns(read_id, telo_info, telo_side, read_len, y_result))
        row['qc_flags'] = merge_qc_flags(extra_qc, y_qc, *end_qc_flags)
        rows.append(row)

    # Write output
    os.makedirs(os.path.dirname(args.output_tsv) or '.', exist_ok=True)
    write_results_tsv(rows, args.output_tsv)

    from collections import Counter
    recomb_counts = Counter(r['recombination_detected'] for r in rows)
    print(f'  Output: {args.output_tsv} ({len(rows)} reads)')
    print(f'  Recombination: {recomb_counts.get(True, 0)} detected, '
          f'{recomb_counts.get(False, 0)} no recombination')
    pct_quick = 100 * n_quick_check_passed / max(len(rows), 1)
    print(f'  Spacer quick check: {n_quick_check_passed}/{len(rows)} reads passed ({pct_quick:.1f}%)')


if __name__ == '__main__':
    main()
