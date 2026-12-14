"""Y' copies on reads: RepeatMasker against a Y' library, then hits -> copies.

Shared by the recombination step (analyze_features.py, y_prime_count_on_read) and the profile
step's library count (count_yprime_copies.py, yprime_count_method: library), so both count Y'
copies the same way. Library entries must be named Y_Prime_... (other RepeatMasker hits are ignored).
"""
import os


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


def clean_y_prime_hits(hits, lengths):
    """RepeatMasker hits -> Y' copies. Consecutive hits are one copy when they overlap by at least
    YPRIME_SAME_BASES_OVERLAP bp, or when together they span no more than YPRIME_ONE_COPY_FACTOR x
    the longest library Y' and neither is already a whole copy (YPRIME_COMPLETE_FRACTION of the
    entry it matched). A merged copy takes the entry of the piece covering the most bases. Copies
    shorter than MIN_YPRIME_COPY_BP are then dropped.
    Returns (copies sorted by start, n_merged, n_dropped)."""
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
