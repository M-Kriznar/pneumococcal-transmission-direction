#!/usr/bin/env python3
import argparse
import gzip
from pathlib import Path
import numpy as np
from pyfaidx import Fasta
import yaml
import sys

NUC = np.array(list("ACGT"))

def choose_alt(base, kappa=2.0, rng=None):
    """Pick alternative nucleotide with Ti/Tv bias."""
    rng = rng or np.random.default_rng()
    base = base.upper()
    if base not in "ACGT":
        return rng.choice(NUC)
    ti = {"A":"G","G":"A","C":"T","T":"C"}[base]
    tvs = [b for b in "ACGT" if b not in (base, ti)]
    choices = [ti] + tvs
    weights = np.array([kappa] + [1,1], float)
    weights /= weights.sum()
    return rng.choice(choices, p=weights)

def write_vcf(path, contigs, records):
    """Write simple VCF."""
    fout = gzip.open(path, "wt") if str(path).endswith(".gz") else open(path,"w")
    with fout as f:
        f.write("##fileformat=VCFv4.2\n")
        for name,length in contigs:
            f.write(f"##contig=<ID={name},length={length}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in records:
            f.write("\t".join([r["chrom"], str(r["pos"]), ".", r["ref"], r["alt"], ".", "PASS", r.get("info",".")])+"\n")

def main():
    ap = argparse.ArgumentParser(description="Simulate genome mutation events for transmission or branch evolution.")
    ap.add_argument("--ref", required=True, help="Input reference FASTA")
    ap.add_argument("--out-fa", required=True, help="Output mutated FASTA")
    ap.add_argument("--out-vcf", required=True, help="Output VCF file (.gz allowed)")
    ap.add_argument("--mode", choices=["transmission","branch","passthrough"], required=True)
    ap.add_argument("--config-yaml", default=None, help="YAML block defining mutation parameters")
    ap.add_argument("--seed", type=int, default=1337)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    fa = Fasta(args.ref, as_raw=True, sequence_always_upper=True)

    cfg = {}
    if args.config_yaml:
        cfg = yaml.safe_load(args.config_yaml)

    out_seqs = {}
    out_records = []

    for chrom in fa.keys():
        seq = str(fa[chrom][:])
        L = len(seq)

        # passthrough
        if args.mode == "passthrough":
            out_seqs[chrom] = seq
            continue

        snp_pos = []
        n_snps = 0
        kappa = float(cfg.get("kappa_titv", 2.0))
        allow_indels = bool(cfg.get("allow_indels", False))
        max_indel_len = int(cfg.get("max_indel_len", 5))
        indel_fraction = float(cfg.get("indel_fraction", 0.01))

        if args.mode == "transmission":
            mean_snps = float(cfg.get("mean_snps", 5))
            n_snps = rng.poisson(lam=mean_snps)
            snp_pos = rng.choice(np.arange(L), size=min(n_snps, L), replace=False)

        elif args.mode == "branch":
            mu_year = float(cfg.get("mu_year", 1e-6))
            T_days  = int(cfg.get("T_days", 30))
            lam = mu_year * (T_days/365.0) * L
            n_snps = rng.poisson(lam=lam)
            snp_pos = rng.choice(np.arange(L), size=min(n_snps, L), replace=False) if n_snps>0 else []

        seq_list = list(seq)
        for p in snp_pos:
            refb = seq_list[p]
            altb = choose_alt(refb, kappa, rng)
            if altb != refb:
                seq_list[p] = altb
                out_records.append({
                    "chrom": chrom,
                    "pos": p+1,
                    "ref": refb,
                    "alt": altb,
                    "info": f"TYPE=SNP;SEED={args.seed}"
                })

        # Optional indel simulation (PacBio-friendly)
        if allow_indels:
            n_indels = int(len(seq_list) * indel_fraction)
            for _ in range(n_indels):
                pos = rng.integers(0, len(seq_list))
                indel_len = rng.integers(1, max_indel_len+1)
                if rng.random() < 0.5:
                    # deletion
                    del seq_list[pos:pos+indel_len]
                    out_records.append({
                        "chrom": chrom,
                        "pos": pos+1,
                        "ref": seq[pos:pos+indel_len],
                        "alt": "-",
                        "info": f"TYPE=DEL;LEN={indel_len};SEED={args.seed}"
                    })
                else:
                    # insertion
                    ins_seq = "".join(rng.choice(NUC, indel_len))
                    seq_list.insert(pos, ins_seq)
                    out_records.append({
                        "chrom": chrom,
                        "pos": pos+1,
                        "ref": "-",
                        "alt": ins_seq,
                        "info": f"TYPE=INS;LEN={indel_len};SEED={args.seed}"
                    })

        out_seqs[chrom] = "".join(seq_list)

    # Write FASTA
    Path(args.out_fa).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_fa, "w") as f:
        for chrom,seq in out_seqs.items():
            f.write(f">{chrom}\n")
            for i in range(0,len(seq),80):
                f.write(seq[i:i+80]+"\n")

    # Write VCF
    Path(args.out_vcf).parent.mkdir(parents=True, exist_ok=True)
    contigs = [(k, len(str(fa[k][:]))) for k in fa.keys()]
    write_vcf(args.out_vcf, contigs, out_records)

    # Log summary
    sys.stderr.write(f"[mutate.py] mode={args.mode}, SNPs={len([r for r in out_records if 'SNP' in r['info']])}, "
                     f"indels={len([r for r in out_records if 'TYPE=IN' in r['info']])}, seed={args.seed}\n")

if __name__ == "__main__":
    main()

