"""Shifted geometry, statistically: medians (and their ~1 sigma statistical error) of
reconstruction quantities that must not depend on where the detector sits.
Usage: invariance_stat.py a/ShipPFA.root b/ShipPFA.root"""
import sys, math, numpy as np, ROOT
def med_err(x):
    x = np.asarray([v for v in x if np.isfinite(v)])
    if len(x) < 5: return float("nan"), float("nan"), 0
    q = np.percentile(x, [16, 50, 84]); return q[1], 1.2533 * (q[2] - q[0]) / 2 / math.sqrt(len(x)), len(x)
def q(path):
    e = ROOT.RDataFrame("EventPFA", path).AsNumpy(); c = ROOT.RDataFrame("Clusters3D", path).AsNumpy()
    r = {}
    r["E_vis_nomu (sim truth)"] = e["E_vis_nomu"]
    r["E_had_reco"] = e["E_had_reco"]
    r["p_mu_reco/p_true"] = e["p_mu_reco"] / np.where(e["p_mu_true"] > 0, e["p_mu_true"], np.nan)
    r["vtx_reco_z - true [mm]"] = e["vtx_reco_z"] - e["vtx_true_z"]
    r["vtx_reco_x - true [mm]"] = e["vtx_reco_x"] - e["vtx_true_x"]
    r["e_dtheta_mrad"] = e["e_dtheta_mrad"]
    n3 = np.bincount(c["window_id"].astype(int)); r["3D clusters/event"] = n3
    lead = {}
    for i, w in enumerate(c["window_id"]):
        if w not in lead or c["E"][i] > c["E"][lead[w]]: lead[w] = i
    L = list(lead.values())
    for k in ("fractal_dimension", "shower_max_X0", "transverse_rms_RM", "onset_gap_lambda", "onset_start_X0"):
        r["lead " + k] = c[k][L]
    r["lead onset_class"] = c["onset_class"][L].astype(float)
    return r
A, B = q(sys.argv[1]), q(sys.argv[2])
for k in A:
    ma, ea, na = med_err(A[k]); mb, eb, nb = med_err(B[k])
    pull = (mb - ma) / math.hypot(ea, eb) if ea == ea and eb == eb and math.hypot(ea, eb) > 0 else float("nan")
    print(f"  {k:28s} {ma:10.3f} ±{ea:6.3f} (N {na:4d})   {mb:10.3f} ±{eb:6.3f} (N {nb:4d})   pull {pull:+5.1f}")
