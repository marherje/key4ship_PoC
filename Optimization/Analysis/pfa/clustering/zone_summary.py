"""Zone study summary: per geometry x zone (A middle of the SiTarget, B 20 layers before its end,
C 10 before) x clustering, from launch_zone_reco.sh outputs.
Usage: zone_summary.py zones_dir out.json"""
import glob, json, math, os, re, sys
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
import numpy as np
import ROOT
sys.path.insert(0, str(_HERE))
from cluster_descr_report import auc

Z, OUT = sys.argv[1], sys.argv[2]
GUNS = {"e-_5GeV": 11, "e-_20GeV": 11, "gamma_5GeV": 22, "pi+_10GeV": 211, "mu-_10GeV": 13,
        "proton_1.5GeV": 2212, "e-_5GeV_t30": 11}
ALGS = ["truth", "cluemod", "cybercluster", "k4clue", "arbor", "arborhits"]
VARS = ["fractal_dimension", "e_over_nhit", "shower_length_X0", "shower_max_X0", "mip_likeness",
        "transverse_rms_RM", "r90_RM", "onset_gap_lambda", "onset_n_stem_layers", "onset_start_mip"]


def lead_rows(path, pdg):
    d = ROOT.RDataFrame("Clusters3D", path).AsNumpy()
    best = {}
    for i in range(len(d["E"])):
        w = int(d["window_id"][i])
        if w not in best or d["E"][i] > d["E"][best[w]]:
            best[w] = i
    rows = [{k: float(d[k][i]) for k in d} for w, i in best.items()
            if abs(int(d["mc_pdg"][i])) == pdg and d["mc_purity"][i] > 0.5]
    n3 = np.bincount(d["window_id"].astype(int))
    # energy of the 3D clusters by detector of their first layer: share that starts in the SiPad
    return rows, float(np.mean(n3[n3 > 0])) if len(n3) else float("nan")


def completeness(path):
    try:
        m = re.search(r"completeness ([\d.]+)", open(path).read())
        return float(m.group(1)) if m else float("nan")
    except OSError:
        return float("nan")


res = []
for geo in sorted(os.listdir(Z)):
    if not os.path.isdir(os.path.join(Z, geo)):
        continue
    for zone in ("A", "B", "C"):
        for alg in ALGS:
            r = {"geo": geo, "zone": zone, "alg": alg}
            S = {}
            for g, pdg in GUNS.items():
                W = os.path.join(Z, geo, zone, g)
                r["compl_" + g] = completeness(os.path.join(W, f"compl_{alg}.txt"))
                f = os.path.join(W, f"ShipPFA_{alg}.root")
                if os.path.isfile(f):
                    try:
                        S[g], r["n3d_" + g] = lead_rows(f, pdg)
                    except Exception:
                        pass
            if "e-_5GeV" in S and S["e-_5GeV"]:
                L = S["e-_5GeV"]
                r["e5_isolated"] = float(np.mean([x["onset_class"] == 2 for x in L]))
                r["e5_sipad_X0"] = float(np.median([x["first_X0"] for x in L]))
            for a, b, key in (("e-_5GeV", "pi+_10GeV", "auc_e_pi"), ("e-_5GeV", "gamma_5GeV", "auc_e_g"),
                              ("pi+_10GeV", "mu-_10GeV", "auc_pi_mu")):
                if a in S and b in S:
                    vals = [auc([x[v] for x in S[a]], [x[v] for x in S[b]])[0] for v in VARS if v in S[a][0]]
                    vals = [v for v in vals if v == v]
                    r[key] = max(vals) if vals else float("nan")
            for g, t in (("e-_5GeV", 0.0), ("e-_5GeV_t30", 0.030)):
                if g in S and S[g]:
                    tt = t / math.sqrt(2)
                    d = [(x["axis_x"] / x["axis_z"] - tt) * 1e3 for x in S[g]] + \
                        [(x["axis_y"] / x["axis_z"] - tt) * 1e3 for x in S[g]]
                    q = np.percentile(d, [16, 84]); r["axis_" + g] = float((q[1] - q[0]) / 2)
            res.append(r)
json.dump(res, open(OUT, "w"), indent=1)
cols = ["compl_e-_5GeV", "compl_e-_20GeV", "compl_gamma_5GeV", "compl_pi+_10GeV", "auc_e_pi", "auc_e_g",
        "axis_e-_5GeV", "e5_isolated"]
print(f"{'geo':7s} {'z':2s} {'alg':13s} " + " ".join(f"{c[-12:]:>12s}" for c in cols))
for r in res:
    print(f"{r['geo']:7s} {r['zone']:2s} {r['alg']:13s} " + " ".join(
        f"{r[c]:12.3f}" if isinstance(r.get(c), float) and r[c] == r[c] else f"{'-':>12s}" for c in cols))
