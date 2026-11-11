"""EM or hadronic? The classifier of "classify, then choose", from the leading cluster's shape.

For every event of the round-4 gun samples, the most energetic cluster of a reference clustering
(argv[1], default nuclue) is described by the ShowerVariables the PFA writes (Clusters3D). The label
is the gun type: electromagnetic (e-, gamma) or hadronic (pi+, p). Prints each variable's AUC and
trains a logistic regression on the baseline (base20) to test it on t00184, the geometry it never
saw. Writes the coefficients to <plots>/tables/classifier_<ref>.json.

Usage: classify_study.py [reference config]
"""
import json, os, sys
import numpy as np
import ROOT
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

ROOT.gErrorIgnoreLevel = ROOT.kError
DATA = os.environ.get("SND_PFA_DATA", "/eos/experiment/ship/user/marquezh/snd_pfa")
Z = f"{DATA}/scratch/zones2"
REF = sys.argv[1] if len(sys.argv) > 1 else "nuclue"
VARS = ["transverse_rms_RM", "r90_RM", "shower_length_X0", "shower_max_X0", "frac_E_X0_0_2", "frac_E_X0_2_5",
        "frac_E_X0_5_10", "frac_E_X0_10_20", "frac_E_X0_20_inf", "mip_likeness", "fractal_dimension",
        "e_over_nhit", "n_layers_hit"]
GUNS = {"e-_5GeV": 1, "e-_20GeV": 1, "e-_5GeV_t30": 1, "gamma_5GeV": 1, "pi+_10GeV": 0, "proton_1.5GeV": 0}


def load(geo):
    X, y = [], []
    for g, lab in GUNS.items():
        for zone in "ABC":
            p = f"{Z}/{geo}/{zone}/{g}/r4/ShipPFA_{REF}.root"
            if not os.path.exists(p):
                continue
            C = ROOT.RDataFrame("Clusters3D", p).AsNumpy(["window_id", "energy"] + VARS)
            best = {}
            for i, w in enumerate(C["window_id"]):
                if int(w) not in best or C["energy"][i] > C["energy"][best[int(w)]]:
                    best[int(w)] = i
            for i in best.values():
                X.append([C[v][i] for v in VARS]); y.append(lab)
    return np.nan_to_num(np.array(X, dtype=float)), np.array(y)


Xb, yb = load("base20")
Xt, yt = load("t00184")
print(f"reference {REF}: {len(yb)} baseline events ({yb.mean():.2f} EM), {len(yt)} t00184 events")
print(f"{'variable':22s} AUC base  AUC t00184")
for j, v in enumerate(VARS):
    a, b = roc_auc_score(yb, Xb[:, j]), roc_auc_score(yt, Xt[:, j])
    print(f"{v:22s} {max(a, 1 - a):.3f}     {max(b, 1 - b):.3f}")
sc = StandardScaler().fit(Xb)
clf = LogisticRegression(max_iter=2000).fit(sc.transform(Xb), yb)
pb, pt = clf.predict_proba(sc.transform(Xb))[:, 1], clf.predict_proba(sc.transform(Xt))[:, 1]
acc = lambda p, y: float(np.mean((p > 0.5) == y))
print(f"logistic regression: AUC base {roc_auc_score(yb, pb):.3f} (train), t00184 {roc_auc_score(yt, pt):.3f} (test); "
      f"accuracy {acc(pb, yb):.3f} / {acc(pt, yt):.3f}")
for name, p, y in (("base20", pb, yb), ("t00184", pt, yt)):
    print(f"  {name}: EM classified EM {np.mean(p[y == 1] > 0.5):.3f}, hadronic classified hadronic {np.mean(p[y == 0] <= 0.5):.3f}")
out = {"reference": REF, "variables": VARS, "mean": sc.mean_.tolist(), "scale": sc.scale_.tolist(),
       "coef": clf.coef_[0].tolist(), "intercept": float(clf.intercept_[0])}
od = f"{DATA}/plots/round4/tables"
os.makedirs(od, exist_ok=True)
json.dump(out, open(f"{od}/classifier_{REF}.json", "w"), indent=1)
print("wrote", f"{od}/classifier_{REF}.json")
