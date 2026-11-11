"""ClusterOnsets + HadronicClusters shape variables vs MC truth on a PFA file.
Usage: onset_eval.py pfa.root [MAXEV]
Clusters with purity > 0.7 and E > 0.5 GeV, labelled by their dominant particle.
Prints the onset class mix per particle type and the AUC of every variable for
e (nu_e CC lepton) vs gamma/pi0, e vs charged hadrons, charged vs neutral hadrons."""
import sys, math, numpy as np
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
from collections import Counter, defaultdict
sys.path.insert(0, str(_HERE.parent))
from podio.root_io import Reader
from pfa_truth import TruthJoin
sys.path.insert(0, str(_HERE))
from cluster_descr_report import auc   # noqa: E402  (reads no rows when imported with no argv dir)
r = Reader(sys.argv[1])
md = r.get("metadata")[0]
dec = lambda L: [n.decode() if isinstance(n, bytes) else n for n in L]
on_names = dec(md.get_parameter("ClusterOnsets_shapeParameterNames"))
sh_names = dec(md.get_parameter("HadronicClusters_shapeParameterNames"))
ev = r.get("events")
CL = ["none", "populated", "isolated", "traversed", "detached"]
rows = []
for i in range(min(len(ev), int(sys.argv[2]) if len(sys.argv) > 2 else 2000)):
    f = ev[i]
    tj = TruthJoin(f)
    lep = tj.primary_lepton(); lep_idx = tj.index_of(lep) if lep is not None else -1
    klass = "NC" if lep is None else {13: "numu CC", 11: "nue CC"}.get(abs(lep.getPDG()), "nutau CC")
    had = list(f.get("HadronicClusters")); ons = list(f.get("ClusterOnsets"))
    for hc, on in zip(had, ons):
        if hc.getEnergy() < 0.5: continue
        acc = {}
        for lc in hc.getClusters():
            for h in lc.getHits():
                for idx, e in tj.cell_truth(h.getCellID()).items():
                    acc[idx] = acc.get(idx, 0.0) + e
        idx, pur = tj.dominant(acc)
        if pur < 0.7 or idx < 0: continue
        pdg = abs(tj.mcs[idx].getPDG())
        lab = ("e" if (idx == lep_idx and pdg == 11) else "g" if pdg in (22, 111) else
               "h+" if pdg in (211, 321, 2212) else "h0" if pdg in (2112, 130, 310, 311) else
               "mu" if pdg == 13 else "other")
        d = dict(zip(on_names, list(on.getShapeParameters())))
        d.update({"sh_" + k: v for k, v in zip(sh_names, list(hc.getShapeParameters()))})
        d.update(lab=lab, cls=CL[on.getType()], klass=klass, E=hc.getEnergy())
        rows.append(d)
    del f
import pickle
pickle.dump(rows, open(sys.argv[1].replace(".root", "_eval.pkl"), "wb"))
print(len(rows), "labelled clusters")
for lab in ("e", "g", "h+", "h0", "mu"):
    s = [x for x in rows if x["lab"] == lab]
    c = Counter(x["cls"] for x in s)
    print(f"  {lab:3s} N={len(s):5d} " + "  ".join(f"{k} {c[k]/max(1,len(s)):.2f}" for k in CL))
# energy-like variables are left out: they separate by the samples' spectra
SKIP = {"lab", "cls", "klass", "E", "sh_energy", "sh_mips", "sh_nhit", "sh_n_points"}
keys = [k for k in rows[0] if k not in SKIP]
for a_, b_ in (("e", "g"), ("e", "h+"), ("h+", "h0"), ("g", "h0")):
    A = [x for x in rows if x["lab"] == a_]; B = [x for x in rows if x["lab"] == b_]
    res = []
    for k in keys:
        s, d = auc([x[k] for x in A], [x[k] for x in B])
        if s == s: res.append((s, k, d, np.nanmedian([x[k] for x in A]), np.nanmedian([x[k] for x in B])))
    res.sort(reverse=True)
    print(f"\n## {a_} vs {b_} (N {len(A)} / {len(B)})")
    for s, k, d, ma, mb in res[:8]:
        print(f"  {str(k):24s} {s:.3f}  {a_}{d}{b_}  {ma:8.3f} {mb:8.3f}")
