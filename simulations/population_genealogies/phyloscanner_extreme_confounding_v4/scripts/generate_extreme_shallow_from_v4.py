#!/usr/bin/env python3
import argparse, csv, math, random
from pathlib import Path
from itertools import combinations

DNA = "ACGT"

def readfa(path):
    name="reference"; seq=[]
    with open(path) as f:
        for line in f:
            line=line.strip()
            if not line: continue
            if line.startswith(">"):
                name=line[1:].split()[0]
            else:
                seq.append(line.upper())
    return name,"".join(seq)

def writefa(path,name,seq):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with open(path,"w") as f:
        f.write(f">{name}\n")
        for i in range(0,len(seq),80):
            f.write(seq[i:i+80]+"\n")

def mutate_at(seq, positions, rng):
    s=list(seq)
    for i in positions:
        s[i]=rng.choice([b for b in DNA if b != s[i]])
    return "".join(s)

def poisson(lam,rng):
    if lam <= 0: return 0
    if lam > 30:
        return max(0,int(round(rng.gauss(lam, math.sqrt(lam)))))
    L=math.exp(-lam); k=0; p=1.0
    while p > L:
        k += 1; p *= rng.random()
    return k-1

def evolve_branch(seq, mu, days, rng):
    lam=mu*len(seq)*(days/365.25)
    n=poisson(lam,rng)
    valid=[i for i,b in enumerate(seq) if b in DNA]
    n=min(n,len(valid))
    pos=set(rng.sample(valid,n)) if n else set()
    return mutate_at(seq,pos,rng),pos,lam

def hd(a,b):
    return sum(x != y for x,y in zip(a,b))

def diffs(a,b):
    return {i for i,(x,y) in enumerate(zip(a,b)) if x != y}

def wc(pos,start,end):
    return sum(start <= x < end for x in pos)

def day0_population(ref,n,target,seed):
    # Transparent star-like starting population.
    # Disjoint founder-specific mutations make the requested mean pairwise
    # distance exact when target*n/2 is integer.
    mean_branch=target/2.0
    lo=int(math.floor(mean_branch)); hi=int(math.ceil(mean_branch))
    total=int(round(mean_branch*n))
    counts=[lo]*n
    for i in range(total-lo*n):
        counts[i]=hi

    rng=random.Random(seed)
    valid=[i for i,b in enumerate(ref) if b in DNA]
    sites=rng.sample(valid,sum(counts))
    clones=[]; cursor=0
    for i,c in enumerate(counts):
        p=set(sites[cursor:cursor+c]); cursor += c
        clones.append(mutate_at(ref,p,random.Random(seed+1000+i)))
    return clones,counts

def branch_four(founder_seq, mu, split1, split2, sampling_day, base_seed):
    """
    Apply exactly the same fixed 4-tip genealogy to one founder:

      founder(day0)
          |
        anc1(split1)
        /        \
     ancA       ancB (split2)
      / \        / \
     t1 t2      t3 t4 (sampling_day)

    Returns tips and branch-position metadata.
    """
    # shared branch 0 -> split1
    anc1,p01,l01=evolve_branch(
        founder_seq, mu, split1,
        random.Random(base_seed+1)
    )

    # parallel internal branches split1 -> split2
    d12=split2-split1
    ancA,p1A,l1A=evolve_branch(
        anc1, mu, d12,
        random.Random(base_seed+2)
    )
    ancB,p1B,l1B=evolve_branch(
        anc1, mu, d12,
        random.Random(base_seed+3)
    )

    # four terminal branches split2 -> day30
    d2T=sampling_day-split2
    tips=[]; terminal=[]
    for k,(parent,off) in enumerate([
        (ancA,4),(ancA,5),(ancB,6),(ancB,7)
    ],1):
        tip,p,lam=evolve_branch(
            parent, mu, d2T,
            random.Random(base_seed+off)
        )
        tips.append(tip)
        terminal.append((p,lam))

    return {
        "tips": tips,
        "shared": p01,
        "internal_A": p1A,
        "internal_B": p1B,
        "terminal": [x[0] for x in terminal],
        "branch_lams": [l01,l1A,l1B] + [x[1] for x in terminal],
    }

ap=argparse.ArgumentParser()
ap.add_argument("--reference",required=True)
ap.add_argument("--outdir",default="shallow_output")
ap.add_argument("--empirical-mu",type=float,default=1.38e-6)
ap.add_argument("--multipliers",default="100")
ap.add_argument("--days",type=float,default=30)
ap.add_argument("--source-founders",type=int,default=8)
ap.add_argument("--descendants-per-founder",type=int,default=4)
ap.add_argument("--target-source-pairwise",type=float,default=25.0)
ap.add_argument("--split1-day",type=float,default=0.1)
ap.add_argument("--split2-day",type=float,default=0.2)
ap.add_argument("--window",type=int,default=5000)
ap.add_argument("--seed",type=int,default=1034)
a=ap.parse_args()

if a.multipliers.strip() != "100":
    raise SystemExit("Locked confounding design: multiplier must remain 100.")
if a.split1_day != 0.1 or a.split2_day != 0.2:
    raise SystemExit("Locked EXTREME_SHALLOW design: split days must remain 0.1 and 0.2.")

if a.source_founders != 8:
    raise SystemExit("Locked design: source-founders must be 8.")
if a.descendants_per_founder != 4:
    raise SystemExit("Locked design: descendants-per-founder must be 4.")
if not (0 < a.split1_day < a.split2_day < a.days):
    raise SystemExit("Require 0 < split1 < split2 < sampling day.")

name,ref=readfa(a.reference); L=len(ref)
out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)

# ------------------------------------------------------------------
# DAY 0: generate and freeze 8 source founders.
# ------------------------------------------------------------------
source0,branch_counts=day0_population(
    ref,a.source_founders,a.target_source_pairwise,a.seed
)

for i,s in enumerate(source0,1):
    writefa(out/"day0_source_genomes"/f"source_founder_{i}.fa",name,s)

pairs=[]; ds=[]
for i,j in combinations(range(a.source_founders),2):
    d=hd(source0[i],source0[j]); ds.append(d); pairs.append([i+1,j+1,d])
obs=sum(ds)/len(ds)

with open(out/"source_day0_pairwise.tsv","w",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["founder_1","founder_2","snp_distance"])
    w.writerows(pairs)

# Transmitted founder chosen ONCE and frozen.
transmitted=random.Random(a.seed+777).randrange(a.source_founders)
sink0=source0[transmitted]

with open(out/"transmission_event.tsv","w") as f:
    f.write("parameter\tvalue\n")
    rows=[
        ("transmission_day",0),
        ("sampling_day",a.days),
        ("bottleneck_size",1),
        ("source_founders_day0",a.source_founders),
        ("transmitted_source_founder",transmitted+1),
        ("descendants_per_founder_day30",a.descendants_per_founder),
        ("source_haplotypes_day30",a.source_founders*a.descendants_per_founder),
        ("sink_haplotypes_day30",a.descendants_per_founder),
        ("target_source_day0_mean_pairwise_snp",a.target_source_pairwise),
        ("observed_source_day0_mean_pairwise_snp",obs),
    ]
    for k,v in rows:
        f.write(f"{k}\t{v}\n")

with open(out/"fixed_genealogy.tsv","w") as f:
    f.write("relative_node\tparent\tday\n")
    f.write("founder\tNA\t0\n")
    f.write(f"ancestor_1\tfounder\t{a.split1_day}\n")
    f.write(f"ancestor_A\tancestor_1\t{a.split2_day}\n")
    f.write(f"ancestor_B\tancestor_1\t{a.split2_day}\n")
    f.write(f"tip_1\tancestor_A\t{a.days}\n")
    f.write(f"tip_2\tancestor_A\t{a.days}\n")
    f.write(f"tip_3\tancestor_B\t{a.days}\n")
    f.write(f"tip_4\tancestor_B\t{a.days}\n")

# Standing source variation at day0, frozen across all mu.
source0_union=set()
for i,j in combinations(range(a.source_founders),2):
    source0_union |= diffs(source0[i],source0[j])

summary=[]
window_rows=[]

for ci,m in enumerate(float(x) for x in a.multipliers.split(",")):
    mu=a.empirical_mu*m
    cond="EXTREME_SHALLOW"
    cdir=out/cond

    # --------------------------------------------------------------
    # SOURCE: SAME branching process applied to EACH of 8 founders.
    # --------------------------------------------------------------
    source_tips=[]
    source_internal_union=set()
    source_all_post_union=set()

    for i,founder_seq in enumerate(source0):
        tree=branch_four(
            founder_seq,mu,a.split1_day,a.split2_day,a.days,
            base_seed=a.seed+100000+ci*10000+i*100
        )
        for j,tip in enumerate(tree["tips"],1):
            source_tips.append(tip)
            writefa(
                cdir/"source_day30"/f"source_founder_{i+1}_tip_{j}.fa",
                name,tip
            )

        internal = set(tree["shared"]) | set(tree["internal_A"]) | set(tree["internal_B"])
        terminals = set().union(*tree["terminal"])
        source_internal_union |= internal
        source_all_post_union |= internal | terminals

    # --------------------------------------------------------------
    # SINK: identical branching process, starting from transmitted founder.
    # --------------------------------------------------------------
    sink_tree=branch_four(
        sink0,mu,a.split1_day,a.split2_day,a.days,
        base_seed=a.seed+200000+ci*10000
    )
    sink_tips=sink_tree["tips"]

    for j,tip in enumerate(sink_tips,1):
        writefa(cdir/"sink_day30"/f"sink_tip_{j}.fa",name,tip)

    sink_internal = (
        set(sink_tree["shared"]) |
        set(sink_tree["internal_A"]) |
        set(sink_tree["internal_B"])
    )
    sink_all_post = sink_internal | set().union(*sink_tree["terminal"])

    # Window-level truth audit
    nw=0
    sink_any1=sink_int1=sink_int2=src_int1=both_int=ctx=0
    sink_all_total=sink_int_total=src_all_total=src_int_total=bg_total=0

    for st in range(0,L,a.window):
        en=min(L,st+a.window); nw+=1

        bg=wc(source0_union,st,en)
        sa=wc(source_all_post_union,st,en)
        si=wc(source_internal_union,st,en)
        ka=wc(sink_all_post,st,en)
        ki=wc(sink_internal,st,en)

        sink_any1 += int(ka>=1)
        sink_int1 += int(ki>=1)
        sink_int2 += int(ki>=2)
        src_int1 += int(si>=1)
        both_int += int(ki>=1 and si>=1)
        ctx += int(ki>=1 and bg>=1)

        sink_all_total += ka
        sink_int_total += ki
        src_all_total += sa
        src_int_total += si
        bg_total += bg

        window_rows.append([
            cond,m,mu,st+1,en,
            bg,sa,si,ka,ki,
            int(si>=1),int(ki>=1),int(ki>=2),
            int(si>=1 and ki>=1),
            int(ki>=1 and bg>=1)
        ])

    source_pair30=[
        hd(source_tips[i],source_tips[j])
        for i,j in combinations(range(len(source_tips)),2)
    ]
    sink_pair30=[
        hd(sink_tips[i],sink_tips[j])
        for i,j in combinations(range(len(sink_tips)),2)
    ]

    # Compare sink tips to the four source tips descended from the SAME
    # day-0 transmitted founder.
    start=transmitted*a.descendants_per_founder
    source_transmitted_desc=source_tips[start:start+a.descendants_per_founder]
    cross=[
        hd(s,t)
        for s in source_transmitted_desc
        for t in sink_tips
    ]

    # Expected mutations per full root->tip path = mu*L*30/365.25
    expected_tip_path=mu*L*(a.days/365.25)

    summary.append([
        cond,m,mu,a.days,
        a.target_source_pairwise,obs,
        transmitted+1,
        len(source_tips),len(sink_tips),
        expected_tip_path,
        nw,
        src_int1,src_int1/nw,
        sink_any1,sink_any1/nw,
        sink_int1,sink_int1/nw,
        sink_int2,sink_int2/nw,
        both_int,both_int/nw,
        ctx,ctx/nw,
        src_all_total/nw,src_int_total/nw,
        sink_all_total/nw,sink_int_total/nw,
        bg_total/nw,
        sum(source_pair30)/len(source_pair30),
        sum(sink_pair30)/len(sink_pair30),
        sum(cross)/len(cross),
    ])

with open(out/"window_truth.tsv","w",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow([
        "condition","mu_multiplier","mu_per_site_year","start","end",
        "source_day0_background_snps",
        "source_all_posttransmission_snps",
        "source_internal_branch_snps",
        "sink_all_posttransmission_snps",
        "sink_internal_branch_snps",
        "source_internal_ge1",
        "sink_internal_ge1",
        "sink_internal_ge2",
        "source_and_sink_internal_ge1",
        "sink_internal_ge1_with_source_day0_context"
    ])
    w.writerows(window_rows)

with open(out/"summary.tsv","w",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow([
        "condition","mu_multiplier","mu_per_site_year","days",
        "target_source_day0_mean_pairwise_snp",
        "observed_source_day0_mean_pairwise_snp",
        "transmitted_source_founder",
        "source_haplotypes_day30",
        "sink_haplotypes_day30",
        "expected_post_snps_per_root_to_tip_path",
        "windows",
        "windows_source_internal_ge1",
        "fraction_source_internal_ge1",
        "windows_sink_any_ge1",
        "fraction_sink_any_ge1",
        "windows_sink_internal_ge1",
        "fraction_sink_internal_ge1",
        "windows_sink_internal_ge2",
        "fraction_sink_internal_ge2",
        "windows_source_and_sink_internal_ge1",
        "fraction_source_and_sink_internal_ge1",
        "windows_sink_internal_ge1_with_source_day0_context",
        "fraction_sink_internal_ge1_with_source_day0_context",
        "mean_source_all_post_snps_per_window",
        "mean_source_internal_snps_per_window",
        "mean_sink_all_post_snps_per_window",
        "mean_sink_internal_snps_per_window",
        "mean_source_day0_background_snps_per_window",
        "mean_source_pairwise_snp_day30",
        "mean_sink_pairwise_snp_day30",
        "mean_sink_to_same_founder_source_descendant_snp_day30"
    ])
    w.writerows(summary)

print("Genome length:",L)
print("Day-0 source founders:",a.source_founders)
print("Day-0 founder branch SNP counts:",branch_counts)
print(f"Observed day-0 source mean pairwise SNP distance: {obs:.3f}")
print("Transmitted source founder:",transmitted+1)
print("Bottleneck size: 1")
print(f"Same fixed branching process in BOTH hosts: day 0 -> {a.split1_day:g} -> {a.split2_day:g} -> {a.days:g}")
print(f"Day-30 source haplotypes: {a.source_founders*a.descendants_per_founder}")
print(f"Day-30 sink haplotypes: {a.descendants_per_founder}")
print()
print("mult\tmu\tE SNP/root-tip\tfrac source internal>=1\tfrac sink internal>=1\tfrac both internal>=1")
for r in summary:
    print(f"{r[1]:g}\t{r[2]:.4g}\t{r[9]:.3f}\t{r[12]:.4f}\t{r[16]:.4f}\t{r[20]:.4f}")
print("Wrote",out/"summary.tsv")
print("Wrote",out/"window_truth.tsv")
