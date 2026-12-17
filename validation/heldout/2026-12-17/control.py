"""Separate supported invocation of the 13 calls affected by the LD driver error."""
from pathlib import Path
import subprocess, sys
binary, dest=sys.argv[1:]
path=Path(dest,"exact")
path.mkdir(parents=True,exist_ok=True)
for row in Path("inputs/commands").read_text().splitlines():
    name,command=row.split("\t")
    if not (name.startswith("ld") or name=="fit1"):
        continue
    prefix=str(path/name)
    args=command.replace("CHAIN",str(path/"ld1.ld.f32")).split()
    run=subprocess.run([binary,*args,"--out",prefix]+(["--exact"] if name=="fit1" else []),capture_output=True)
    Path(prefix+".status").write_text(str(run.returncode))
    Path(prefix+".stderr").write_bytes(run.stderr)
    run.check_returncode()
