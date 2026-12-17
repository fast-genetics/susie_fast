"""Prepare the per-call ledger from the two comparisons and check the complete inventory."""
import csv
from pathlib import Path
import sys
from collections import Counter
root = sys.argv[1]
manifest = Path("manifest.sha256").read_text().splitlines()
ids = [s.split()[1] for s in manifest[1:] if s.startswith("# ")]
assert len(ids) == len(set(ids)) == 600
rows = {}
for ext in ("r","cli"):
    with open(root+"-"+ext+".tsv") as inp:
        for mode,name,diff,*extra in csv.reader(inp,delimiter="\t"):
            assert (mode,name) not in rows
            rows[mode,name] = diff or "same"
            if ext == "r" and extra[0] and not extra[0].startswith("coverage["):
                raise ValueError("unexplained change between modes: "+name)
assert len(rows)==1200
for mode in ("exact","default"):
    print(mode,Counter(rows[mode,i]=="same" for i in ids))
with open(root+".tsv","w") as f:
    print("call","exact vs reference","default vs reference",sep="\t",file=f)
    for name in ids:
        print(name,rows["exact",name],rows["default",name],sep="\t",file=f)
