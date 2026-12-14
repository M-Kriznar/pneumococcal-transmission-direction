#!/usr/bin/env python3
import argparse
import random
from pathlib import Path

def read_fasta(path):
    seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            seq.append(line.upper())
    return "".join(seq)

def write_errorfree_fastq(path, haplotypes, coverages, read_len, seed, prefix):
    rng = random.Random(seed)
    total = 0

    with open(path, "w") as f:
        for hidx, (seq, cov) in enumerate(zip(haplotypes, coverages), 1):
            L = len(seq)
            rl = min(read_len, L)
            n = int(round(cov * L / rl))
            max_start = L - rl

            for r in range(1, n + 1):
                st = rng.randint(0, max_start) if max_start > 0 else 0
                read = seq[st:st + rl]
                qual = "I" * len(read)
                rid = f"{prefix}_h{hidx}_r{r}_start{st+1}"
                f.write(f"@{rid}\n{read}\n+\n{qual}\n")

            total += n

    return total

def collect_source_haplotypes(run_dir):
    files = sorted(
        (run_dir / "true_genomes" / "source").glob("founder_*_tip_*.fa"),
        key=lambda p: (
            int(p.stem.split("_")[1]),
            int(p.stem.split("_")[3])
        )
    )
    if len(files) != 32:
        raise RuntimeError(f"{run_dir}: expected 32 source haplotypes, found {len(files)}")
    return [read_fasta(p) for p in files]

def collect_sink_haplotypes(run_dir):
    files = sorted(
        (run_dir / "true_genomes" / "sink").glob("tip_*.fa"),
        key=lambda p: int(p.stem.split("_")[1])
    )
    if len(files) != 4:
        raise RuntimeError(f"{run_dir}: expected 4 sink haplotypes, found {len(files)}")
    return [read_fasta(p) for p in files]

ap = argparse.ArgumentParser()
ap.add_argument("--runs-root", default="runs")
ap.add_argument("--seed", type=int, default=1034)
ap.add_argument("--read-length", type=int, default=10000)
ap.add_argument("--source-total-coverage", type=float, default=100.0)
ap.add_argument("--sink-total-coverage", type=float, default=50.0)
a = ap.parse_args()

conditions = ["mu_1x", "mu_10x", "mu_100x", "mu_1000x"]
runs_root = Path(a.runs_root)

for ci, cond in enumerate(conditions):
    run_dir = runs_root / cond / f"seed_{a.seed}"

    if not run_dir.exists():
        raise RuntimeError(f"Missing run directory: {run_dir}")

    source_haps = collect_source_haplotypes(run_dir)
    sink_haps = collect_sink_haplotypes(run_dir)

    # Host-level coverage:
    # source 100x / 32 = 3.125x per haplotype
    # sink    50x / 4  = 12.5x per haplotype
    source_cov = [a.source_total_coverage / len(source_haps)] * len(source_haps)
    sink_cov = [a.sink_total_coverage / len(sink_haps)] * len(sink_haps)

    ns = write_errorfree_fastq(
        run_dir / "source.fastq",
        source_haps,
        source_cov,
        a.read_length,
        a.seed + 300000 + ci,
        "source"
    )

    nk = write_errorfree_fastq(
        run_dir / "sink.fastq",
        sink_haps,
        sink_cov,
        a.read_length,
        a.seed + 400000 + ci,
        "sink"
    )

    truth = run_dir / "truth" / "parameters.tsv"
    if truth.exists():
        rows = []
        with open(truth) as f:
            for line in f:
                if line.startswith("source_total_coverage\t"):
                    line = f"source_total_coverage\t{a.source_total_coverage}\n"
                elif line.startswith("sink_total_coverage\t"):
                    line = f"sink_total_coverage\t{a.sink_total_coverage}\n"
                elif line.startswith("source_reads\t"):
                    line = f"source_reads\t{ns}\n"
                elif line.startswith("sink_reads\t"):
                    line = f"sink_reads\t{nk}\n"
                rows.append(line)

        with open(truth, "w") as f:
            f.writelines(rows)

    print(
        f"{cond}: source={ns} reads (~{a.source_total_coverage:g}x total), "
        f"sink={nk} reads (~{a.sink_total_coverage:g}x total)"
    )

print("\nOnly FASTQs and coverage/read-count entries in truth/parameters.tsv were changed.")
print("All true genomes, transmitted founder, mutations, and genealogies are untouched.")
