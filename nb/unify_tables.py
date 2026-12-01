import argparse

import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("--base", required=True, help="table to use as base for other tables")
parser.add_argument("--mod", required=True, help="table to process and modify")
parser.add_argument("--out", required=True, help="Where to save output table")
args = parser.parse_args()

rows = {}
# We will just fully replace rows in later files that have the same
# element in the first column with the row from this file.
with open(args.base, "r") as base_file:
    for l in base_file.readlines():
        if "&" not in l: continue
        else:
            split = l.split("&")
            k = split[0].strip()
            rows[k] = l

with open(args.mod, "r") as modify_file:
    with open(args.out, "w") as out_file:
        for l in modify_file.readlines():
            split = l.split("&")
            k = split[0].strip()
            if k in rows.keys():
                out_file.writelines(rows[k])
            else:
                out_file.writelines(l)
