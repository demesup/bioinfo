import gzip
import random
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")


@dataclass(frozen=True)
class Sample:
    index: int
    start: int  # position in the genome; only used to check the result, never to rebuild
    seq: str

    @property
    def end(self):
        return self.start + len(self.seq)


@dataclass(frozen=True)
class Join:
    first: int  # sample whose end overlaps the next one
    second: int  # sample that starts where the overlap ends
    overlap: int


@dataclass
class Contig:
    seq: str
    chain: list = field(default_factory=list)


def read_genome(path):
    path = Path(path)
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    name = ""
    parts = []
    with opener(path, "rt", encoding="ascii") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line.startswith(">"):
                if parts:
                    break
                name = line[1:]
                continue
            parts.append(line.upper())
    genome = "".join(parts)
    if not genome:
        raise ValueError(f"no sequence found in {path.name}")
    return name, genome


def find_genomes(root):
    root = Path(root)
    if not root.is_dir():
        return []
    return sorted(
        path
        for path in root.rglob("*")
        if path.is_file() and path.name.lower().endswith(FASTA_SUFFIXES)
    )


def draw_samples(genome, count, min_len, max_len, seed=None):
    rng = random.Random(seed)
    samples = []
    for index in range(count):
        length = rng.randint(min_len, max_len)
        start = rng.randint(0, len(genome) - length)
        samples.append(Sample(index, start, genome[start:start + length]))
    return samples


def drop_contained(samples):
    kept = []
    for a in samples:
        contained = any(
            b.index != a.index
            and a.seq in b.seq
            and (len(b.seq) > len(a.seq) or b.index < a.index)
            for b in samples
        )
        if not contained:
            kept.append(a)
    return kept


def find_joins(samples, min_overlap):
    # A join means: the end of sample a is exactly the start of sample b.
    starts_with = defaultdict(list)
    for sample in samples:
        starts_with[sample.seq[:min_overlap]].append(sample)

    joins = []
    for a in samples:
        for cut in range(1, len(a.seq) - min_overlap + 1):
            tail = a.seq[cut:]
            for b in starts_with.get(tail[:min_overlap], ()):
                if b.index != a.index and len(tail) <= len(b.seq) and b.seq.startswith(tail):
                    joins.append(Join(a.index, b.index, len(tail)))
    return joins


def greedy_rebuild(samples, joins):
    # Longest overlaps first. A join is kept only if neither side is already
    # used and it does not close a loop, so every kept join extends a chain.
    by_index = {sample.index: sample for sample in samples}
    group = {sample.index: sample.index for sample in samples}

    def root(index):
        while group[index] != index:
            group[index] = group[group[index]]
            index = group[index]
        return index

    next_join = {}
    has_prev = set()
    accepted = []
    for join in sorted(joins, key=lambda j: (-j.overlap, j.first, j.second)):
        if join.first in next_join or join.second in has_prev:
            continue
        if root(join.first) == root(join.second):
            continue
        group[root(join.first)] = root(join.second)
        next_join[join.first] = join
        has_prev.add(join.second)
        accepted.append(join)

    contigs = []
    for sample in samples:
        if sample.index in has_prev:
            continue
        seq = sample.seq
        chain = [sample.index]
        current = sample.index
        while current in next_join:
            join = next_join[current]
            seq += by_index[join.second].seq[join.overlap:]
            current = join.second
            chain.append(current)
        contigs.append(Contig(seq, chain))
    contigs.sort(key=lambda contig: -len(contig.seq))
    return accepted, contigs


def n50(lengths):
    total = sum(lengths)
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running * 2 >= total:
            return length
    return 0


def uncovered_runs(samples, genome_length):
    depth = [0] * (genome_length + 1)
    for sample in samples:
        depth[sample.start] += 1
        depth[sample.end] -= 1
    runs = []
    running = 0
    run_start = None
    for position in range(genome_length):
        running += depth[position]
        if running == 0 and run_start is None:
            run_start = position
        elif running > 0 and run_start is not None:
            runs.append((run_start, position))
            run_start = None
    if run_start is not None:
        runs.append((run_start, genome_length))
    return runs


def rebuild(genome, samples, min_overlap):
    kept = drop_contained(samples)
    joins = find_joins(kept, min_overlap)
    accepted, contigs = greedy_rebuild(kept, joins)

    by_index = {sample.index: sample for sample in samples}
    wrong_joins = sum(
        1
        for join in accepted
        if by_index[join.second].start
        != by_index[join.first].start + len(by_index[join.first].seq) - join.overlap
    )

    candidates = defaultdict(list)
    for join in joins:
        candidates[(join.first, join.overlap)].append(join.second)
    ambiguous = sum(1 for targets in candidates.values() if len(set(targets)) > 1)

    gaps = uncovered_runs(samples, len(genome))
    covered = len(genome) - sum(end - start for start, end in gaps)
    positions = [(contig, genome.find(contig.seq)) for contig in contigs]
    placed = [(contig, pos) for contig, pos in positions if pos >= 0]
    comparison = None
    if placed:
        best, pos = placed[0]
        original = genome[pos:pos + len(best.seq)]
        identical = sum(a == b for a, b in zip(best.seq, original))
        comparison = {
            "start": pos + 1,
            "end": pos + len(best.seq),
            "missing_start": pos,
            "missing_end": len(genome) - pos - len(best.seq),
            "identical": identical,
            "mismatches": len(best.seq) - identical,
        }

    return {
        "genome_length": len(genome),
        "sample_count": len(samples),
        "kept_count": len(kept),
        "contained_count": len(samples) - len(kept),
        "mean_depth": sum(len(sample.seq) for sample in samples) / len(genome),
        "covered_bases": covered,
        "uncovered_runs": gaps,
        "uncovered_bases": len(genome) - covered,
        "join_candidates": len(joins),
        "join_accepted": len(accepted),
        "wrong_joins": wrong_joins,
        "ambiguous_joins": ambiguous,
        "contigs": [
            {"seq": contig.seq, "length": len(contig.seq), "samples": len(contig.chain), "genome_pos": pos}
            for contig, pos in positions
        ],
        "contig_count": len(contigs),
        "n50": n50([len(contig.seq) for contig in contigs]),
        "longest": len(contigs[0].seq) if contigs else 0,
        "exact": len(contigs) == 1 and contigs[0].seq == genome,
        "comparison": comparison,
    }
