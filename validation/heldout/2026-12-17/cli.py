from pathlib import Path
import sys, subprocess
binary, dest=sys.argv[1:]
for mode in ("exact","default"):
    path=Path(dest,mode)
    path.mkdir(exist_ok=True,parents=True)
    for row in Path("inputs/commands").read_text().splitlines():
        name,command=row.split("\t")
        prefix=str(path/name)
        args=command.replace("CHAIN",str(path/"ld1.ld.f32")).split()
        run=subprocess.run([binary,*args,"--out",prefix]+(["--exact"] if mode=="exact" else []),capture_output=True)
        Path(prefix+".status").write_text(str(run.returncode))
        Path(prefix+".stderr").write_bytes(run.stderr)
        Path(prefix+".stdout").write_bytes(run.stdout)
        print(mode,name,run.returncode)
