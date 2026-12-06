import json,sys,glob,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from d_common_post import mech
for f in sys.argv[1:]:
    d=json.load(open(f)); m=mech(d); st=d["steps"]
    k=m["step"] if m else None
    print(os.path.basename(f), "nodes",st[0]["nodes"], d["timing"], d["summary"]["status"])
    if m: print("   F_mech %.6f slope %s fr %.3e regions %s"%(m["F_mech"],m["dF_dm_per_m"],m["force_rel_mech"],st[k].get("force_rel_regions")))
    print("   min force_rel over all steps %.3e"%min(r["max_force_rel"] for r in st))
