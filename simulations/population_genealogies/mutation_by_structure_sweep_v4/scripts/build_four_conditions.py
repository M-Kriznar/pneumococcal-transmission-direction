#!/usr/bin/env python3
import argparse, math, random, shutil
from pathlib import Path

DNA='ACGT'; READ_LEN=10000; SOURCE_COV=100.0; SINK_COV=50.0
EMPIRICAL_MU=1.38e-6; MU=None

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
    if lam<=0: return 0
    if lam>30: return max(0,int(round(rng.gauss(lam,math.sqrt(lam)))))
    L=math.exp(-lam); k=0; p=1.0
    while p>L: k+=1; p*=rng.random()
    return k-1

def evolve_branch(seq,mu,days,rng):
    lam=mu*len(seq)*(days/365.25); n=poisson(lam,rng)
    valid=[i for i,b in enumerate(seq) if b in DNA]; n=min(n,len(valid))
    pos=set(rng.sample(valid,n)) if n else set()
    return mutate_at(seq,pos,rng)

def branch_four(founder,base_seed):
    a1=evolve_branch(founder,MU,10.0,random.Random(base_seed+1))
    a=evolve_branch(a1,MU,10.0,random.Random(base_seed+2))
    b=evolve_branch(a1,MU,10.0,random.Random(base_seed+3))
    return [
      evolve_branch(a,MU,10.0,random.Random(base_seed+4)),
      evolve_branch(a,MU,10.0,random.Random(base_seed+5)),
      evolve_branch(b,MU,10.0,random.Random(base_seed+6)),
      evolve_branch(b,MU,10.0,random.Random(base_seed+7)),
    ]

def hd(a,b): return sum(x!=y for x,y in zip(a,b))

def load(folder):
    fs=sorted(Path(folder).glob('*.fa'))
    if not fs: raise SystemExit(f'No FASTA files in {folder}')
    return fs,[readfa(x)[1] for x in fs]

def apportion(weights,total):
    raw=[w*total for w in weights]; c=[int(math.floor(x)) for x in raw]
    for i in sorted(range(len(raw)), key=lambda i: raw[i]-c[i], reverse=True)[:total-sum(c)]: c[i]+=1
    return c

def write_reads(haps,weights,cov,ref_len,out,prefix,seed):
    total=int(round(cov*ref_len/READ_LEN)); cc=apportion(weights,total); rng=random.Random(seed)
    with open(out,'w') as f:
        rid=0
        for hi,(seq,n) in enumerate(zip(haps,cc),1):
            for _ in range(n):
                st=rng.randint(0,len(seq)-READ_LEN); r=seq[st:st+READ_LEN]
                f.write(f'@{prefix}_h{hi}_r{rid}\n{r}\n+\n{"I"*len(r)}\n'); rid+=1
    return total

def write_condition(out,ref_path,seed,multiplier,source,sink,sw,kw,truth):
    out.mkdir(parents=True,exist_ok=True); _,ref=readfa(ref_path)
    sr=write_reads(source,sw,SOURCE_COV,len(ref),out/'source.fastq','source',seed+100)
    kr=write_reads(sink,kw,SINK_COV,len(ref),out/'sink.fastq','sink',seed+200)
    shutil.copyfile(ref_path,out/'reference.fasta')
    (out/'InputFileList.csv').write_text('source.bam,reference.fasta,source\nsink.bam,reference.fasta,sink\n')
    with open(out/'simulation_truth.tsv','w') as f:
        f.write('parameter\tvalue\n')
        rows=[('seed',seed),('mu_multiplier',multiplier),('mu_per_site_year',MU),('read_length',READ_LEN),
              ('source_total_coverage',SOURCE_COV),('sink_total_coverage',SINK_COV),
              ('source_haplotypes',len(source)),('sink_haplotypes',len(sink)),('source_reads',sr),('sink_reads',kr)] + truth
        for k,v in rows: f.write(f'{k}\t{v}\n')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--base-sweep',required=True)
    ap.add_argument('--reference',required=True)
    ap.add_argument('--outroot',required=True)
    ap.add_argument('--seed',type=int,required=True)
    ap.add_argument('--multiplier',type=float,required=True)
    a=ap.parse_args(); seed=a.seed
    global MU
    MU=EMPIRICAL_MU*a.multiplier
    base=Path(a.base_sweep); outroot=Path(a.outroot); ref=Path(a.reference)
    d0=base/'day0_source_genomes'
    mult_label=f'{a.multiplier:g}'
    mu_dir=base/f'mu_{mult_label}x'
    _,founders=load(d0); source_files,source=load(mu_dir/'source_day30'); _,sink_bn1=load(mu_dir/'sink_day30')
    if len(founders)!=8 or len(source)!=32 or len(sink_bn1)!=4: raise SystemExit('Unexpected v4 haplotype counts')
    tx=random.Random(seed+777).randrange(8)
    # Verify against original script's transmission truth.
    truth_file=base/'transmission_event.tsv'
    txt=truth_file.read_text(); expected=f'transmitted_source_founder\t{tx+1}'
    if expected not in txt: raise SystemExit(f'Transmitted-founder audit failed for seed {seed}: expected founder {tx+1}')

    # BN1: exact v4 genealogy at the requested mutation multiplier, equal mixtures.
    write_condition(outroot/'BN1'/f'seed_{seed}',ref,seed,a.multiplier,source,sink_bn1,[1/32]*32,[1/4]*4,
      [('family','direct_transmission'),('condition','BN1'),('bottleneck_size',1),('transmitted_source_founder',tx+1),('mixture','equal')])

    # BN5: transmitted founder + four genetically nearest day-0 founders.
    ranked=sorted((hd(founders[tx],s),i) for i,s in enumerate(founders) if i!=tx)
    selected=[tx]+[i for _,i in ranked[:4]]; sink=[]
    for fi in selected:
        if fi==tx: tips=list(sink_bn1)
        else: tips=branch_four(founders[fi],seed+300000+(fi+1)*100)
        sink.extend(tips)
    write_condition(outroot/'BN5'/f'seed_{seed}',ref,seed,a.multiplier,source,sink,[1/32]*32,[1/20]*20,
      [('family','bottleneck_width'),('condition','BN5'),('bottleneck_size',5),('transmitted_source_founder',tx+1),
       ('selected_source_founders_1based',','.join(str(i+1) for i in selected)),('mixture','equal')])

    # T99: exact BN1 genomes; 99% of sampled source reads come from transmitted founder's 4 descendants.
    # File ordering is founder_1 tips 1-4, ..., founder_8 tips 1-4 in the original v4 output.
    txshape=[0.99*0.50,0.99*0.20,0.99*0.20,0.99*0.10]; other=0.01/28.0; sw=[]
    for fi in range(8): sw += (txshape if fi==tx else [other]*4)
    write_condition(outroot/'T99'/f'seed_{seed}',ref,seed,a.multiplier,source,sink_bn1,sw,[0.70,0.10,0.10,0.10],
      [('family','turnover'),('condition','T99'),('bottleneck_size',1),('transmitted_source_founder',tx+1),
       ('source_transmitted_founder_clade_fraction',0.99),('sink_weights','0.70,0.10,0.10,0.10')])

    # CA_32v32_DAY0: both labelled hosts independently descend from all 8 frozen day-0 founders.
    ca_s=[]; ca_k=[]
    for fi,f in enumerate(founders):
        ca_s += branch_four(f,seed+500000+(fi+1)*100)
        ca_k += branch_four(f,seed+600000+(fi+1)*100)
    write_condition(outroot/'CA_32v32_DAY0'/f'seed_{seed}',ref,seed,a.multiplier,ca_s,ca_k,[1/32]*32,[1/32]*32,
      [('family','common_ancestor'),('condition','CA_32v32_DAY0'),('direct_source_to_sink','no'),
       ('shared_unsampled_population','all_8_day0_founders'),('host_richness','32_vs_32'),('mixture','equal')])
    print(f'seed {seed}: tx founder={tx+1}; BN5 founders={[i+1 for i in selected]}')

if __name__=='__main__': main()
