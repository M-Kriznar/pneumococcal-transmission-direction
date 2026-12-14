import sys
import ete3
import re

if len(sys.argv) == 1:
    sys.stderr.write("Need at least one tree\n")
    quit()

outfile = sys.argv[-1]
distance_cutoff = float(sys.argv[1])
with open(outfile, "w") as O:
    for tree in sys.argv[2:-1]:
        sys.stderr.write("Analysing {}...".format(tree))
        t = ete3.Tree(tree)
        leaves = t.get_leaf_names()
        dists = {}
        for l in leaves:
            # Explicitly skip the outgroup AP017971.1
            if l == "AP017971.1":
                continue
            # Use regex to extract the sample name as everything before '_output'
            match = re.search(r"^(.*?)_output", l)
            if not match:
                sys.stderr.write("Skipping leaf '{}', does not match expected pattern.\n".format(l))
                continue
            sample_name = match.group(1)
            dist = t.get_distance(l)
            # Record the smallest distance for each sample
            if sample_name not in dists or dist < dists[sample_name]:
                dists[sample_name] = dist

        if len(dists) < 2:
            sys.stderr.write("Less than 2 sources found in tree {}. Skipping.\n".format(tree))
            continue

        # Sort distances from the root for all samples and consider the two closest
        sorted_dists = sorted(dists.values())
        if sorted_dists[0] == sorted_dists[1]:
            sys.stderr.write("The two closest sources are equally distant from the root!\n")
            continue
        elif sorted_dists[0] < distance_cutoff and sorted_dists[1] < distance_cutoff:
            sys.stderr.write("None of the two closest sources pass the distance cutoff!\n")
            continue
        else:
            sys.stderr.write("Tree looks OK\n")
            O.write(tree + "\n")

