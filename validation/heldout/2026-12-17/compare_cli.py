import csv, gzip, json, sys
from pathlib import Path
from collections import defaultdict

refs=defaultdict(dict)
for line in Path("decoded.tsv").read_text().splitlines():
    case,k,*values=line.split("\t")
    refs[case][k]=values
def table(name):
    with (gzip.open(name,"rt") if name.endswith(".gz") else open(name)) as f:
        return list(csv.DictReader(f,delimiter="\t"))
def compare(root,mode,name):
    p=str(Path(root,mode,name))
    ref=refs[name]
    def check(k,a,b):
        if a!=b:
            raise ValueError(f"{k}: {str(a)[:65]} != {str(b)[:65]}")
    def numbers(k,actual):
        expected=ref.get(k,[])
        check(k+" length",len(expected),len(actual))
        for j,(a,b) in enumerate(zip(expected,actual)):
            check(f"{k}[{j+1}]",float(a).hex(),float(b).hex())
    status=int(Path(p+".status").read_text())
    err=Path(p+".stderr").read_text()
    check("exit",{"short":2,"corrupt":1,"fit4":3}.get(name,0),status)
    if name=="short":
        check("diagnostic",True,"inputs/cut.f64" in err and "expected" in err)
        return
    if name=="corrupt":
        r=table(p+".regions.tsv")
        check("status",["input_error"]*2,[x["status"] for x in r])
        check("diagnostic",True,all("cut.gz" in x["message"] for x in r))
        return
    if name.startswith("ld"):
        for s,t in [(".ld.f32",""),(".ld.vars",".vars")]:
            a=Path("answers/"+name+".unphased.vcor1.bin"+t).read_bytes()
            b=Path(p+s).read_bytes()
            check(s+" length",len(a),len(b))
            if a!=b: raise ValueError(s+" byte "+str(next(i+1 for i,(x,y) in enumerate(zip(a,b)) if x!=y)))
        meta=json.loads(Path(p+".ld.json").read_text())
        check("variants",len(b.splitlines()),meta["variants"])
        check("founders",481,meta["samples"])
        return
    fit=name.startswith("fit")
    ids=Path("answers/ld1.unphased.vcor1.bin.vars").read_text().splitlines()
    if fit:
        meta=json.loads(Path(p+".summary.json").read_text())
        if name=="fit4":
            check("message",ref["error"][0],meta["error"])
            check("stderr",True,meta["error"] in err)
            return
        check("status","ok",meta["status"])
        check("exact",mode=="exact",meta["exact_mode"])
        check("n_variants",len(ids),meta["n_variants"])
        check("coverage_corrected_sets",0,meta["coverage_corrected_sets"])
        for k in ("elbo","V","lbf"): numbers(k,meta[k])
        for k in ("sigma2","null_index"): numbers(k,[meta[k]])
        for k in ("alpha","mu","mu2","lbf_variable"):
            rows=[r.split() for r in Path(p+"."+k+".tsv").read_text().splitlines()]
            check("widths",[len(ids)]*len(ref["V"]),list(map(len,rows)))
            numbers(k,[x for row in rows for x in row])
    else:
        regions=table(p+".regions.tsv")
        check("order",["target","gap"],[r["region_id"] for r in regions])
        check("status",ref["status"],[r["status"] for r in regions])
        meta=regions[0]
        for k in ("n_sumstats","n_used","n_panel","n_flipped","n","max_abs_z"): numbers(k,[meta[k]])
        check("message","",meta["message"])
        check("gap",0,int(regions[1]["n_sumstats"]))
    check("L",len(ref["V"]),int(meta["L" if fit else "fitted_L"]))
    check("converged",ref["converged"][0],str(meta["converged"]).upper())
    numbers("niter",[meta["niter"]])
    variants=table(p+".variants.tsv"+("" if fit else ".gz"))
    check("ids",ids,[r["id" if fit else "panel_id"] for r in variants])
    numbers("pip",[v["pip"] for v in variants])
    if fit:
        scores=[float(x["z"]) for x in table("inputs/z")]
        if name=="fit3": scores=[0.0]*len(ids)
        check("z",scores,[float(v["z"]) for v in variants])
    else:
        data={x["rsid"]:x for x in table("inputs/stats")}
        for v in variants:
            x=data[v["panel_id"]]
            for k,h in [("ref","other_allele"),("alt","effect_allele"),("pos","base_pair_location")]: check(k,x[h],v[k])
            for k,h in [("beta","beta"),("se","standard_error")]: check(k,float(x[h]).hex(),float(v[k]).hex())
            check("flipped",v["alt"]=="C",v["flipped"]=="TRUE")
            check("z",(float(x["beta"])/float(x["standard_error"])).hex(),float(v["z"]).hex())
    cs=table(p+".cs.tsv")
    check("cs count",len(ref.get("cs",[])),len(cs))
    check("n_cs",len(cs),int(meta["n_credible_sets" if fit else "n_cs"]))
    numbers("coverage",[c["coverage"] for c in cs])
    numbers("purity",[c[k+"_abs_corr"] for c in cs for k in ("min","mean","median")])
    for i,c in enumerate(cs):
        check("cs label","L"+ref["cs_index"][i],c["cs"])
        members=[int(j) for j in ref["cs"][i].split(",")]
        check("size",len(members),int(c["size"]))
        check("members",members,[j+1 for j,v in enumerate(variants) if c["cs"] in v["cs"].split(",")])
        if fit: check("members field",ref["cs"][i],c["members"])
        top=max(members,key=lambda j:float(ref["pip"][j-1]))
        check("top_id",ids[top-1],c["top_id" if fit else "top_panel_id"])
        check("top_pip",float(ref["pip"][top-1]).hex(),float(c["top_pip"]).hex())
for mode in ("exact","default"):
    for line in Path("inputs/commands").read_text().splitlines():
        name=line.split()[0]
        if len(sys.argv)>2 and (mode!="exact" or not (name.startswith("ld") or name=="fit1")): continue
        try:
            compare(sys.argv[1],mode,name)
            diff=""
        except Exception as e:
            diff=str(e)
        print(mode,name,diff,sep="\t")
