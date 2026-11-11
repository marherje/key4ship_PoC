"""Separation power of the prototype ShowerVariables / ClusterOnset variables.

Usage: cluster_descr_report.py rows_dir
Reads every rows_*.pkl from cluster_descr_study.py and prints, per comparison, the
ROC AUC of each variable (max(AUC, 1-AUC), with the direction) and the medians.
Gun samples: the leading 3D cluster of each event, if the gun particle dominates it.
GENIE: clusters with purity > 0.7 and E > 0.5 GeV, labelled by their dominant particle.
"""
import sys, glob, pickle, math
import numpy as np

VARS = ["length_X0", "zbary_X0", "max_X0", "frac_E_first_3X0", "mip_likeness", "rms_RM", "r90_RM",
        "fractal_dimension", "e_over_nhit", "n_stem_planes", "stem_X0", "stem_mip_first", "stem_mip_mean",
        "start_mip", "E_env", "n_near3d", "gap_X0_pfa", "gap_X0_true", "ip_pfa", "ip_true"]

def auc(a, b):
    a = np.asarray([x for x in a if x == x and math.isfinite(x)])
    b = np.asarray([x for x in b if x == x and math.isfinite(x)])
    if len(a) < 5 or len(b) < 5:
        return float("nan"), ""
    allv = np.concatenate([a, b])
    ranks = allv.argsort().argsort() + 1.0
    # average ranks for ties
    _, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True)
    sums = np.bincount(inv, weights=ranks)
    ranks = (sums / cnt)[inv]
    ra = ranks[:len(a)].sum()
    u = ra - len(a) * (len(a) + 1) / 2
    A = u / (len(a) * len(b))
    return (A, ">") if A >= 0.5 else (1 - A, "<")



if __name__ == "__main__":
    rows = []
    for f in sorted(glob.glob(sys.argv[1] + "/rows_*.pkl")):
        rows += pickle.load(open(f, "rb"))["rows"]

    GUN_PDG = {"e-": 11, "pi+": 211, "mu-": 13, "gamma": 22, "proton": 2212}


    def gun_rows(prefix, start="SiTarget"):
        out = []
        by_ev = {}
        for r in rows:
            s = r["sample"]
            if not s.startswith("gun_" + prefix + "_"):
                continue
            if (start == "SiTarget") == s.endswith("_z200"):
                continue
            if "_t30" in s and start != "t30":
                continue
            if start == "t30" and "_t30" not in s:
                continue
            k = (s, r["event"])
            if k not in by_ev or r["E"] > by_ev[k]["E"]:
                by_ev[k] = r
        for r in by_ev.values():
            if abs(r["pdg"]) == GUN_PDG[prefix] and r["purity"] > 0.5:
                out.append(r)
        return out


    def genie(sel):
        return [r for r in rows if r["sample"] == "genie" and r["purity"] > 0.7 and r["E"] > 0.5 and sel(r)]


    def compare(title, A, B, la, lb, top=8):
        print(f"\n## {title}   N({la})={len(A)}  N({lb})={len(B)}")
        res = []
        for v in VARS:
            a = [r[v] for r in A]; b = [r[v] for r in B]
            s, d = auc(a, b)
            if s != s:
                continue
            nan_a = sum(1 for x in a if x != x) / max(1, len(a)); nan_b = sum(1 for x in b if x != x) / max(1, len(b))
            res.append((s, v, d, np.nanmedian(a), np.nanmedian(b), nan_a, nan_b))
        res.sort(reverse=True)
        print(f"  {'variable':20s} {'AUC':>5s}  {la} vs {lb} medians   (NaN frac)")
        for s, v, d, ma, mb, na, nb in res[:top]:
            print(f"  {v:20s} {s:5.3f}  {la}{d}{lb}  {ma:8.3f} {mb:8.3f}   ({na:.2f},{nb:.2f})")


    e = gun_rows("e-"); g = gun_rows("gamma"); pi = gun_rows("pi+"); mu = gun_rows("mu-"); p = gun_rows("proton")
    compare("guns, SiTarget start: e- vs gamma", e, g, "e", "g")
    for E in ("1GeV", "2GeV", "5GeV", "20GeV"):
        compare(f"guns {E}: e- vs gamma", [r for r in e if f"_{E}" in r["sample"]],
                [r for r in g if f"_{E}" in r["sample"]], "e", "g", top=5)
    compare("guns, SiTarget start: e- vs pi+", e, pi, "e", "pi")
    compare("guns: EM (e+gamma) vs hadronic (pi+)", e + g, pi, "EM", "had")
    compare("guns: pi+ vs mu-", pi, mu, "pi", "mu")
    compare("guns: proton vs pi+", p, pi, "p", "pi")
    compare("guns, MTC start (z200): e- vs pi+", gun_rows("e-", "z200"), gun_rows("pi+", "z200"), "e", "pi")

    ge = genie(lambda r: r["is_lepton"] and abs(r["pdg"]) == 11)
    gg = genie(lambda r: abs(r["pdg"]) in (22, 111))
    gh = genie(lambda r: abs(r["pdg"]) in (211, 321, 2212))
    gn = genie(lambda r: abs(r["pdg"]) in (2112, 130, 310, 311))
    compare("GENIE: primary e (nue CC) vs gamma/pi0 clusters", ge, gg, "e", "g")
    compare("GENIE: primary e vs charged hadrons", ge, gh, "e", "h+")
    compare("GENIE: charged vs neutral hadrons (detached start?)", gh, gn, "h+", "h0")
    compare("isolation: e- gun vs nue CC primary e", e, ge, "gun", "nueCC")

    print("\n## Detector of the first layer, GENIE purity>0.7 clusters")
    for lab, s in [("e", ge), ("g", gg), ("h+", gh), ("h0", gn)]:
        if s:
            c = np.bincount([r["det_first"] for r in s], minlength=3)
            print(f"  {lab:3s} SiTarget {c[0]:5d}  SiPad {c[1]:5d}  MTC {c[2]:5d}")
