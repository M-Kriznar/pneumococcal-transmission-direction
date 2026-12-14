#!/usr/bin/env python3
import argparse, shutil
from pathlib import Path
from v4_utils import *

ap=argparse.ArgumentParser()
ap.add_argument('--parent',required=True,help='validated best_case_mu_sweep_symmetric_v4 directory')
ap.add_argument('--outroot',required=True)
a=ap.parse_args()
parent=Path(a.parent); outroot=Path(a.outroot)
ref=parent/'reference.fasta'; mu100=parent/'sweep_output'/'mu_100x'; d0=parent/'sweep_output'/'day0_source_genomes'
for p in [ref,mu100/'source_day30',mu100/'sink_day30',d0]:
    if not p.exists(): raise SystemExit(f'Missing validated v4 input: {p}')

name,_=readfa(ref)
_,source_haps=load_fasta_dir(mu100/'source_day30')
_,existing_sink=load_fasta_dir(mu100/'sink_day30')
d0_files,d0_haps=load_fasta_dir(d0)
if len(source_haps)!=32 or len(existing_sink)!=4 or len(d0_haps)!=8:
    raise SystemExit(f'Expected 32 source, 4 existing sink, 8 day0 founders; got {len(source_haps)}, {len(existing_sink)}, {len(d0_haps)}')

# Original transmitted founder is 6 (1-based). Rank the other day-0 founders by SNP distance to founder 6.
tx_idx=5; tx=d0_haps[tx_idx]
ranked=sorted([(hd(tx,s),i) for i,s in enumerate(d0_haps) if i != tx_idx],key=lambda x:(x[0],x[1]))
print('founder6 nearest ranking:',[(i+1,d) for d,i in ranked])

for bn in [2,3,5]:
    selected=[tx_idx]+[i for _,i in ranked[:bn-1]]
    sink_haps=[]; sink_labels=[]
    for fi in selected:
        if fi == tx_idx:
            # Preserve the exact validated BN=1 sink subtree for founder 6.
            tips=list(existing_sink)
        else:
            # Fixed per-founder seeds, independent of bottleneck condition, so shared founders
            # have identical sink subtrees in BN2/BN3/BN5.
            tree=branch_four(d0_haps[fi],MU,10.0,20.0,30.0,SEED+300000+(fi+1)*100)
            tips=tree['tips']
        sink_haps.extend(tips)
        sink_labels.extend([f'founder_{fi+1}_tip_{j}' for j in range(1,5)])

    cond=f'BN{bn}'
    od=outroot/cond/'seed_1034'
    sw=[1/len(source_haps)]*len(source_haps); kw=[1/len(sink_haps)]*len(sink_haps)
    distances=[hd(tx,d0_haps[i]) for i in selected]
    truth=[('family','bottleneck_width'),('condition',cond),('direct_source_to_sink','yes'),
           ('transmission_day',0),('sampling_day',30),('bottleneck_size',bn),
           ('selected_source_founders_1based',','.join(str(i+1) for i in selected)),
           ('distance_from_founder6_snps',','.join(map(str,distances))),
           ('descendants_per_transmitted_founder',4),('source_mixture','equal'),('sink_mixture','equal')]
    sr,kr,_,_=write_run_files(od,ref,source_haps,sink_haps,sw,kw,truth)
    # Keep explicit sink genomes for audit.
    gd=od/'truth_sink_genomes'; gd.mkdir(parents=True,exist_ok=True)
    for lab,seq in zip(sink_labels,sink_haps): writefa(gd/f'{lab}.fa',name,seq)
    print(cond,'selected',[i+1 for i in selected],'sink haps',len(sink_haps),'reads',sr,kr)
