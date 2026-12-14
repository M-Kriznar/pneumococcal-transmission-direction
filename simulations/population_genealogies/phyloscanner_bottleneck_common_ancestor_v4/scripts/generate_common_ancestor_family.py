#!/usr/bin/env python3
import argparse, random
from pathlib import Path
from v4_utils import *

ap=argparse.ArgumentParser()
ap.add_argument('--parent',required=True,help='validated best_case_mu_sweep_symmetric_v4 directory')
ap.add_argument('--outroot',required=True)
a=ap.parse_args()
parent=Path(a.parent); outroot=Path(a.outroot)
ref=parent/'reference.fasta'; d0=parent/'sweep_output'/'day0_source_genomes'
for p in [ref,d0]:
    if not p.exists(): raise SystemExit(f'Missing validated v4 input: {p}')
name,_=readfa(ref); _,founders=load_fasta_dir(d0)
if len(founders)!=8: raise SystemExit(f'Expected 8 frozen day0 founders, got {len(founders)}')
f6=founders[5]

def save_condition(cond,source_haps,sink_haps,truth):
    od=outroot/cond/'seed_1034'; sw=[1/len(source_haps)]*len(source_haps); kw=[1/len(sink_haps)]*len(sink_haps)
    sr,kr,_,_=write_run_files(od,ref,source_haps,sink_haps,sw,kw,[('family','common_ancestor')]+truth)
    gd=od/'truth_genomes'; gd.mkdir(parents=True,exist_ok=True)
    for host,haps in [('source',source_haps),('sink',sink_haps)]:
        for j,seq in enumerate(haps,1): writefa(gd/f'{host}_hap_{j}.fa',name,seq)
    print(cond,'source haps',len(source_haps),'sink haps',len(sink_haps),'reads',sr,kr)

# 1) Same unsampled founder seeds both hosts at day 0; no direct source->sink transmission.
s=branch_four(f6,MU,10.0,20.0,30.0,SEED+410000)['tips']
k=branch_four(f6,MU,10.0,20.0,30.0,SEED+420000)['tips']
save_condition('CA_4v4_DAY0',s,k,[('condition','CA_4v4_DAY0'),('direct_source_to_sink','no'),
    ('shared_unsampled_founder','founder_6'),('shared_trunk_days',0),('source_acquisition_day',0),('sink_acquisition_day',0),
    ('source_sampling_day',30),('sink_sampling_day',30),('host_richness','4_vs_4')])

# 2) Both hosts independently acquire all 8 frozen reservoir founders at day 0.
source=[]; sink=[]
for fi,f in enumerate(founders):
    source += branch_four(f,MU,10.0,20.0,30.0,SEED+500000+(fi+1)*100)['tips']
    sink   += branch_four(f,MU,10.0,20.0,30.0,SEED+600000+(fi+1)*100)['tips']
save_condition('CA_32v32_DAY0',source,sink,[('condition','CA_32v32_DAY0'),('direct_source_to_sink','no'),
    ('shared_unsampled_population','all_8_day0_founders'),('shared_trunk_days',0),('source_acquisition_day',0),('sink_acquisition_day',0),
    ('source_sampling_day',30),('sink_sampling_day',30),('host_richness','32_vs_32')])

# 3) An unsampled lineage evolves for 10 days, then simultaneously seeds both hosts.
shared,_,_=evolve_branch(f6,MU,10.0,random.Random(SEED+430000))
# Both hosts have 20 days from acquisition to sampling; preserve 1/3 and 2/3 split proportions.
s=branch_four(shared,MU,20.0/3.0,40.0/3.0,20.0,SEED+431000)['tips']
k=branch_four(shared,MU,20.0/3.0,40.0/3.0,20.0,SEED+432000)['tips']
save_condition('CA_4v4_SHARED10',s,k,[('condition','CA_4v4_SHARED10'),('direct_source_to_sink','no'),
    ('shared_unsampled_founder','founder_6'),('shared_trunk_days',10),('source_acquisition_day',10),('sink_acquisition_day',10),
    ('source_sampling_day',30),('sink_sampling_day',30),('host_richness','4_vs_4')])

# 4) Staggered acquisition: source splits from the common lineage at day 0;
# the unsampled chain continues for 10 days before independently seeding sink.
s=branch_four(f6,MU,10.0,20.0,30.0,SEED+440000)['tips']
intermediate,_,_=evolve_branch(f6,MU,10.0,random.Random(SEED+441000))
k=branch_four(intermediate,MU,20.0/3.0,40.0/3.0,20.0,SEED+442000)['tips']
save_condition('CA_4v4_STAGGER10',s,k,[('condition','CA_4v4_STAGGER10'),('direct_source_to_sink','no'),
    ('shared_unsampled_founder','founder_6'),('source_acquisition_day',0),('sink_acquisition_day',10),
    ('unsampled_chain_between_split_days',10),('source_sampling_day',30),('sink_sampling_day',30),('host_richness','4_vs_4')])
