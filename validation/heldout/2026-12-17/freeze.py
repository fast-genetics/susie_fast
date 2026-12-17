"""Generate on a fresh reference run. Compare with the published manifest."""
from pathlib import Path
import hashlib
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
calls = []
for name in ['0.14.2.txt','0.12.35.txt','commands']:
    calls += Path('inputs',name).read_text().splitlines()
assert len(calls)==600
paths = [Path(n) for n in ('cases.R','model.R','original.R','pipeline.R','prepare.sh','simulate.py','conditions.md',
         'base.unphased.vcor1.bin','base.unphased.vcor1.bin.vars','panel.bed','panel.bim','panel.fam','panel.trait2.sumstats.tsv')]
paths += list(Path('inputs').iterdir())
for c in calls:
    name=c.split()[0]
    if name.startswith('ld'):
        paths.extend(Path('answers',name+'.unphased.vcor1.bin'+s) for s in ('','.vars'))
    else:
        paths.append(Path('answers',name))
print('# Both modes. R calls use model.R arguments on inputs/<src>. CLI appends --out PREFIX. CHAIN is ld1.ld.f32.')
for c in calls:
    print('#',c)
for p in sorted(paths):
    print(sha(p),'',p)
