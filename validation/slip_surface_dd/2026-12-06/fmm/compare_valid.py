"""Compare F_mech of the opt-in backends with the dense T-9 refine results (g/refine/*.json, read-only)."""
import glob, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for f in sorted(glob.glob(os.path.join(HERE, sys.argv[1] if len(sys.argv) > 1 else "runs-valid", "*.json"))):
    d = json.load(open(f))
    for cid, c in d["cases"].items():
        ref_f = os.path.join(HERE, "..", "g", "refine", f"g-{d['gid']}-ch{d['chord']:g}-h{d['spacing']:g}-{cid}.json")
        if not os.path.exists(ref_f):
            continue
        r = json.load(open(ref_f)); Fr = r["mech"]["F_mech"]
        rows.append(dict(backend=d["backend"], file=os.path.basename(f), gid=d["gid"], case=cid, chord=d["chord"], spacing=d["spacing"], n=d["n"],
                         F_dense_t9=Fr, F=c["F_mech"], rel_diff=(c["F_mech"] - Fr) / Fr, steps=c["steps"], steps_t9=len(r["steps"]),
                         build_s=d["build_s"], opening_init_s=d["opening_init_s"], dense_build_t9_s=r["timing"]["contact_build_s"],
                         path_s=c["path_s"], path_t9_s=r["timing"]["path_s"]))
for x in rows:
    print(f"{x['backend']:12s} {x['gid']} {x['case']} n={x['n']} F={x['F']:.10f} dense(T-9)={x['F_dense_t9']:.10f} rel={x['rel_diff']:+.2e} steps {x['steps']}/{x['steps_t9']} build {x['build_s']:.0f}s(+open {x['opening_init_s']:.0f}s) vs T-9 dense {x['dense_build_t9_s']:.0f}s path {x['path_s']:.1f}/{x['path_t9_s']:.1f}s")
json.dump(rows, open(os.path.join(HERE, "compare-valid.json"), "w"), indent=1)
