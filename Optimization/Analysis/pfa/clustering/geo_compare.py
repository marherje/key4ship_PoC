"""Same guns, two geometries: Clusters3D of the leading cluster per event (dominated by the
gun particle). Usage: geo_compare.py label1=dir1:pattern label2=dir2:pattern
pattern with {g}, e.g. /eos/.../onset/ShipPFA_{g}.root or /eos/.../variant/{g}/ShipPFA.root"""
import sys, math, numpy as np, ROOT
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
from cluster_descr_report import auc
GUNS = {"e-_5GeV": 11, "e-_20GeV": 11, "gamma_5GeV": 22, "pi+_10GeV": 211, "mu-_10GeV": 13,
        "e-_5GeV_t30": 11, "proton_1.5GeV": 2212}
CL = ["none", "populated", "isolated", "traversed", "detached"]
VARS = ["fractal_dimension", "e_over_nhit", "transverse_rms_RM", "r90_RM", "shower_max_X0",
        "shower_length_X0", "mip_likeness", "onset_gap_lambda", "onset_n_stem_layers", "onset_start_mip"]
def lead(path, pdg):
    d = ROOT.RDataFrame("Clusters3D", path).AsNumpy()
    best = {}
    for i in range(len(d["E"])):
        w = int(d["window_id"][i])
        if w not in best or d["E"][i] > d["E"][best[w]]: best[w] = i
    out = []
    for w, i in best.items():
        if abs(int(d["mc_pdg"][i])) == pdg and d["mc_purity"][i] > 0.5:
            out.append({k: float(d[k][i]) for k in d if k not in ("window_id",)})
    n3 = np.bincount(np.array(d["window_id"], dtype=int))
    return out, float(np.median(n3[n3 > 0]))
for arg in sys.argv[1:]:
    lab, pat = arg.split("=", 1)
    print(f"\n=== {lab}")
    S = {}
    for g, pdg in GUNS.items():
        try:
            S[g], n3 = lead(pat.format(g=g), pdg)
        except Exception as e:
            print(f"  {g}: missing ({e.__class__.__name__})"); continue
        cls = np.bincount([int(r["onset_class"]) for r in S[g]], minlength=5) / max(1, len(S[g]))
        print(f"  {g:14s} N={len(S[g]):3d} clusters/ev {n3:4.0f}  " + " ".join(f"{c} {x:.2f}" for c, x in zip(CL, cls)) +
              "  | " + " ".join(f"{v.replace('onset_','')} {np.nanmedian([r[v] for r in S[g]]):.2f}" for v in ("fractal_dimension", "shower_max_X0", "transverse_rms_RM", "onset_gap_lambda")))
    for a, b in (("e-_5GeV", "pi+_10GeV"), ("e-_5GeV", "gamma_5GeV"), ("pi+_10GeV", "mu-_10GeV"), ("proton_1.5GeV", "pi+_10GeV")):
        if a in S and b in S:
            res = sorted(((auc([r[v] for r in S[a]], [r[v] for r in S[b]])[0], v) for v in VARS), reverse=True)
            print(f"  AUC {a} vs {b}: " + ", ".join(f"{v} {s:.2f}" for s, v in res[:3] if s == s))
    for g, t in (("e-_5GeV", 0.0), ("e-_5GeV_t30", 0.030)):
        if g in S:
            tt = t / math.sqrt(2)
            r = [(x["axis_x"] / x["axis_z"] - tt) * 1e3 for x in S[g]] + [(x["axis_y"] / x["axis_z"] - tt) * 1e3 for x in S[g]]
            q = np.percentile(r, [16, 50, 84]); print(f"  axis {g}: median {q[1]:+.1f} sigma68 {(q[2]-q[0])/2:.1f} mrad/projection")
