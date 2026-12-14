"""Y' copies per read with a Y' library (yprime_count_method: library), the profile step's
alternative to the probe count. Uses the recombination step's search and copy rules
(yprime_copies.py: RepeatMasker, pieces of one copy merged, copies < 500 bp dropped), so the
count matches the recombination step's y_prime_count_on_read for the same reads and library.

Two commands:
  extract  <label.bed> <genome.fasta> <out.fasta>
           the label BED's Y' copies (rows <end>_Y_Prime_<n>) cut from the genome, one entry
           Y_Prime_<end><n> each (an empty file when the reference has no Y')
  count    <anchor_reads.fasta> <library.fasta> <out.tsv> [threads]
           one row per read: read_id, y_prime_library_count, y_prime_library_positions
           (start-end of each copy on the read)
"""
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from extract_yprime_fasta import load_reference, reverse_complement
from yprime_copies import clean_y_prime_hits, load_y_prime_lengths, repeatmasker_y_primes
from yprime_reference import Y_PRIME_ROW

COLUMNS = ['read_id', 'y_prime_library_count', 'y_prime_library_positions']


def library_entries(bed_path, genome):
    """[(name, sequence)] of the BED's Y' copies; BED coordinates are 0-based half-open."""
    entries = []
    with open(bed_path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(f) < 4:
                continue
            m = Y_PRIME_ROW.match(f[3])
            if not m:
                continue
            if f[0] not in genome:
                raise ValueError(f"{bed_path}: contig {f[0]} of {f[3]} is not in the genome FASTA")
            seq = genome[f[0]][int(f[1]):int(f[2])]
            if len(f) > 4 and f[4] == '-':
                seq = reverse_complement(seq)
            entries.append((f"Y_Prime_{m.group(1)}{f[3].rsplit('_', 1)[1]}", seq.upper()))
    return entries


def extract(bed_path, genome_path, out_path):
    entries = library_entries(bed_path, load_reference(genome_path))
    with open(out_path, 'w') as w:
        for name, seq in entries:
            w.write(f'>{name}\n{seq}\n')
    if not entries:
        print(f"WARNING: {bed_path} has no Y' copies; wrote an empty library", file=sys.stderr)
    print(f"{len(entries)} Y' copies -> {out_path}")


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}


def count(reads_path, library_path, out_path, threads=4):
    reads = read_fasta(reads_path) if os.path.getsize(reads_path) else {}
    lengths = load_y_prime_lengths(library_path)
    hits = {}
    if reads and lengths:
        tmp = tempfile.mkdtemp(prefix='yp_count_', dir=os.environ.get('TMPDIR'))
        try:
            hits = repeatmasker_y_primes(reads, library_path, tmp, threads)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    with open(out_path, 'w') as w:
        w.write('\t'.join(COLUMNS) + '\n')
        for rid in reads:
            copies, _, _ = clean_y_prime_hits(hits.get(rid, []), lengths)
            pos = ';'.join(f"{c['match_start']}-{c['match_end']}" for c in copies)
            w.write(f'{rid}\t{len(copies)}\t{pos}\n')
    print(f"{len(reads)} reads, {sum(1 for r in reads if hits.get(r))} with Y' hits -> {out_path}")


def main(argv):
    if len(argv) >= 4 and argv[0] == 'extract':
        extract(*argv[1:4])
    elif len(argv) >= 4 and argv[0] == 'count':
        count(argv[1], argv[2], argv[3], int(argv[4]) if len(argv) > 4 else 4)
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main(sys.argv[1:])
