#! /usr/bin/env python
import sys
import argparse
import os.path
import math

def main(args):
    vcfs = [x for x in os.listdir(".") if x[-4:]==".vcf"]
    positions = set()
    samples = []
    for vcf in vcfs:
        for l in open(vcf):
            row = l.strip().split()
            if l[0]=="#": continue
            positions.add(int(row[1]))
        samples.append(vcf.replace(".vcf",""))

    max_window = args.window * math.ceil(max(positions)/args.window)
    good_windows = []
    for i in range(1, max_window, args.window):
        num_snps = len([pos for pos in range(i,i+args.window) if pos in positions])
        if num_snps>=args.minsnps:
            good_windows.append(("%s,%s" % (i,i+args.window)))

    print(good_windows)
    with open("Positions_file_%s_%s_%s.txt" % (args.window,args.minsnps,"_".join(samples)),"w") as O:
        O.write("%s\n" % (",".join(good_windows)))



parser = argparse.ArgumentParser(description='tbprofiler script',formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument('window',type=int,help='Directory containing results')
parser.add_argument('minsnps',type=int,help='Database name')
parser.set_defaults(func=main)

args = parser.parse_args()
args.func(args)
