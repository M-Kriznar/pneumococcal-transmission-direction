#!/usr/bin/env python3
import argparse, math, random
from pathlib import Path

READ_LEN=10000
SOURCE_COV=100.0
SINK_COV=50.0
SEED=1034

def readfa(path):
    seq=[]
    with open(path) as f:
        for line in f:
            line=line.strip()
            if line and not line.startswith('>'):
                seq.append(line.upper())
    return ''.join(seq)

def load_haps(folder, pattern):
    files=sorted(Path(folder).glob(pattern))
    if not files: raise SystemExit(f'No haplotypes found: {folder}/{pattern}')
    return files,[readfa(x) for x in files]

def counts(weights,total):
    raw=[w*total for w in weights]; c=[int(math.floor(x)) for x in raw]
    for i in sorted(range(len(raw)), key=lambda i: raw[i]-c[i], reverse=True)[:total-sum(c)]: c[i]+=1
    return c

def write_reads(haps,weights,cov,ref_len,out,prefix,seed):
    total=int(round(cov*ref_len/READ_LEN)); cc=counts(weights,total); rng=random.Random(seed)
    with open(out,'w') as f:
        rid=0
        for hi,(seq,n) in enumerate(zip(haps,cc),1):
            for _ in range(n):
                st=rng.randint(0,len(seq)-READ_LEN)
                r=seq[st:st+READ_LEN]
                f.write(f'@{prefix}_h{hi}_r{rid}\n{r}\n+\n{"I"*len(r)}\n'); rid+=1
    return total,cc

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--condition', choices=['SHALLOW','TURNOVER','SHALLOW_TURNOVER'], required=True)
    ap.add_argument('--genome-dir', required=True, help='directory containing source_day30/ and sink_day30/')
    ap.add_argument('--reference', required=True)
    ap.add_argument('--outdir', required=True)
    a=ap.parse_args()
    out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)
    ref=readfa(a.reference)
    sf,sh=load_haps(Path(a.genome_dir)/'source_day30','*.fa')
    kf,kh=load_haps(Path(a.genome_dir)/'sink_day30','*.fa')
    if len(sh)!=32 or len(kh)!=4: raise SystemExit(f'Expected 32 source and 4 sink haps, got {len(sh)} and {len(kh)}')
    if a.condition=='SHALLOW':
        sw=[1/32]*32; kw=[0.25]*4
    else:
        # transmitted founder is founder 6; source files sort founder_1... founder_8 with four tips each.
        # founder-6 descendants collectively 80%: 40/16/16/8%; other 28 tips share 20% equally.
        sw=[]
        other=0.20/28
        for fi in range(8):
            sw += ([0.40,0.16,0.16,0.08] if fi==5 else [other]*4)
        kw=[0.70,0.10,0.10,0.10]
    sr,sc=write_reads(sh,sw,SOURCE_COV,len(ref),out/'source.fastq','source',SEED+100)
    kr,kc=write_reads(kh,kw,SINK_COV,len(ref),out/'sink.fastq','sink',SEED+200)
    (out/'reference.fasta').write_text(Path(a.reference).read_text())
    (out/'InputFileList.csv').write_text('source.bam,reference.fasta,source\nsink.bam,reference.fasta,sink\n')
    with open(out/'mixture_truth.tsv','w') as f:
        f.write('parameter\tvalue\n')
        f.write(f'condition\t{a.condition}\nsource_total_coverage\t{SOURCE_COV}\nsink_total_coverage\t{SINK_COV}\nread_length\t{READ_LEN}\n')
        f.write('source_weights\t'+','.join(map(str,sw))+'\n')
        f.write('sink_weights\t'+','.join(map(str,kw))+'\n')
        f.write(f'source_reads\t{sr}\nsink_reads\t{kr}\n')
    print(a.condition, 'source reads',sr,'sink reads',kr)

if __name__=='__main__': main()
