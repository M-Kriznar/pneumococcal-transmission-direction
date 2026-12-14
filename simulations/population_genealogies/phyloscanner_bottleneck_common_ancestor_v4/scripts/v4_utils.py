#!/usr/bin/env python3
import math, random, shutil
from pathlib import Path

DNA='ACGT'
READ_LEN=10000
SOURCE_COV=100.0
SINK_COV=50.0
SEED=1034
EMPIRICAL_MU=1.38e-6
MU_MULTIPLIER=100.0
MU=EMPIRICAL_MU*MU_MULTIPLIER

def readfa(path):
    name='reference'; seq=[]
    with open(path) as f:
        for line in f:
            line=line.strip()
            if not line: continue
            if line.startswith('>'): name=line[1:].split()[0]
            else: seq.append(line.upper())
    return name,''.join(seq)

def writefa(path,name,seq):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with open(path,'w') as f:
        f.write(f'>{name}\n')
        for i in range(0,len(seq),80): f.write(seq[i:i+80]+'\n')

def mutate_at(seq,positions,rng):
    s=list(seq)
    for i in positions: s[i]=rng.choice([b for b in DNA if b != s[i]])
    return ''.join(s)

def poisson(lam,rng):
    if lam <= 0: return 0
    if lam > 30: return max(0,int(round(rng.gauss(lam,math.sqrt(lam)))))
    L=math.exp(-lam); k=0; p=1.0
    while p > L:
        k += 1; p *= rng.random()
    return k-1

def evolve_branch(seq,mu,days,rng):
    lam=mu*len(seq)*(days/365.25)
    n=poisson(lam,rng)
    valid=[i for i,b in enumerate(seq) if b in DNA]
    n=min(n,len(valid))
    pos=set(rng.sample(valid,n)) if n else set()
    return mutate_at(seq,pos,rng),pos,lam

def branch_four(founder_seq,mu,split1,split2,sampling_day,base_seed):
    anc1,p01,l01=evolve_branch(founder_seq,mu,split1,random.Random(base_seed+1))
    d12=split2-split1
    ancA,p1A,l1A=evolve_branch(anc1,mu,d12,random.Random(base_seed+2))
    ancB,p1B,l1B=evolve_branch(anc1,mu,d12,random.Random(base_seed+3))
    d2T=sampling_day-split2
    tips=[]; terminal=[]
    for parent,off in [(ancA,4),(ancA,5),(ancB,6),(ancB,7)]:
        tip,p,lam=evolve_branch(parent,mu,d2T,random.Random(base_seed+off))
        tips.append(tip); terminal.append((p,lam))
    return {'tips':tips,'shared':p01,'internal_A':p1A,'internal_B':p1B,
            'terminal':[x[0] for x in terminal],
            'branch_lams':[l01,l1A,l1B]+[x[1] for x in terminal]}

def hd(a,b): return sum(x != y for x,y in zip(a,b))

def load_fasta_dir(folder):
    files=sorted(Path(folder).glob('*.fa'))
    if not files: raise SystemExit(f'No FASTA files in {folder}')
    return files,[readfa(x)[1] for x in files]

def apportion(weights,total):
    raw=[w*total for w in weights]
    c=[int(math.floor(x)) for x in raw]
    for i in sorted(range(len(raw)),key=lambda i:raw[i]-c[i],reverse=True)[:total-sum(c)]: c[i]+=1
    return c

def write_reads(haps,weights,cov,ref_len,out,prefix,seed):
    if len(haps) != len(weights): raise SystemExit('haplotype/weight length mismatch')
    if abs(sum(weights)-1.0) > 1e-10: raise SystemExit(f'weights sum to {sum(weights)}')
    total=int(round(cov*ref_len/READ_LEN)); cc=apportion(weights,total); rng=random.Random(seed)
    with open(out,'w') as f:
        rid=0
        for hi,(seq,n) in enumerate(zip(haps,cc),1):
            if len(seq) < READ_LEN: raise SystemExit('reference/haplotype shorter than read length')
            for _ in range(n):
                st=rng.randint(0,len(seq)-READ_LEN); r=seq[st:st+READ_LEN]
                f.write(f'@{prefix}_h{hi}_r{rid}\n{r}\n+\n{"I"*len(r)}\n'); rid += 1
    return total,cc

def write_run_files(out,reference,source_haps,sink_haps,source_weights,sink_weights,truth_rows):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    _,ref=readfa(reference)
    sr,sc=write_reads(source_haps,source_weights,SOURCE_COV,len(ref),out/'source.fastq','source',SEED+100)
    kr,kc=write_reads(sink_haps,sink_weights,SINK_COV,len(ref),out/'sink.fastq','sink',SEED+200)
    shutil.copyfile(reference,out/'reference.fasta')
    (out/'InputFileList.csv').write_text('source.bam,reference.fasta,source\nsink.bam,reference.fasta,sink\n')
    with open(out/'simulation_truth.tsv','w') as f:
        f.write('parameter\tvalue\n')
        base=[('seed',SEED),('mu_multiplier',MU_MULTIPLIER),('mu_per_site_year',MU),
              ('read_length',READ_LEN),('source_total_coverage',SOURCE_COV),('sink_total_coverage',SINK_COV),
              ('source_haplotypes',len(source_haps)),('sink_haplotypes',len(sink_haps)),
              ('source_reads',sr),('sink_reads',kr),
              ('source_weights',','.join(map(str,source_weights))),('sink_weights',','.join(map(str,sink_weights)))]
        for k,v in base+list(truth_rows): f.write(f'{k}\t{v}\n')
    return sr,kr,sc,kc
