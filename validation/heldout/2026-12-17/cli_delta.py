"""Compare every non-timing CLI output from the spent set with the first run."""
import sys,json,gzip
from pathlib import Path
def stable(path,root):
    data=path.read_bytes()
    if path.suffix==".gz": data=gzip.decompress(data)
    if path.suffix==".json":
        obj=json.loads(data)
        return {k:v for k,v in obj.items() if not k.startswith("seconds") and k!="susie_fast_version"}
    if path.name.endswith(".regions.tsv"):
        rows=data.splitlines()
        cols=[i for i,k in enumerate(rows[0].split(b"\t")) if not k.startswith(b"seconds")]
        return [[line.split(b"\t")[i] for i in cols] for line in rows]
    if path.suffix==".stderr":
        lines=[line for line in data.splitlines() if not (b"s reading the panel index" in line or b"s for the matrix" in line)]
        return b"\n".join(lines).replace((root+"/").encode(),b"OUT/")
    return data
def load(root):
    return {str(p.relative_to(root)):stable(p,root) for p in Path(root).glob("*/*") if not p.name.startswith("0.")}
a,b=map(load,sys.argv[1:])
d=[k for k in sorted(a.keys()|b.keys()) if a.get(k)!=b.get(k)]
print(len(a),len(b),"changed",d)
assert not d
