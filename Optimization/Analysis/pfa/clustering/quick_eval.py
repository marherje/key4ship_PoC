"""Fast figures of merit of a 3D clustering, from the job7 RNTuples alone (seconds).

For iterating on an algorithm: cone_compare.py gives the exact purity and completeness
from the hits' MC truth, but needs the full edm4hep output and minutes per file. This
reads Clusters3D / EventPFA only, so the truth is the cluster level one:
  * purity        energy-weighted mean of the clusters' mc_purity;
  * completeness  per (event, dominant MC particle), the dominant energy of its best
                  cluster over the dominant energy of all its clusters (energy the
                  clustering left out entirely, or that sits under another particle,
                  is not seen, so this is above cone_compare's);
  * electron      in nu_e CC, the purity and completeness of the primary electron's best
                  cluster, and the q68 of the angle between its axis and the electron
                  (overall and by vertex detector);
  * clusters per event.
Muons (|pdg| 13) are left out of completeness, as in cone_compare.py.

Usage: quick_eval.py label=ShipPFA.root [...] [--json out.json]
"""
import json, sys
import numpy as np
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
args = [a for a in sys.argv[1:] if not a.startswith("--")]
jout = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
if jout in args:
    args.remove(jout)


def evaluate(path):
    C = ROOT.RDataFrame("Clusters3D", path).AsNumpy(
        ["window_id", "energy", "mc_index", "mc_pdg", "mc_purity", "is_primary_lepton"])
    E = ROOT.RDataFrame("EventPFA", path).AsNumpy(
        ["window_id", "flavour_true", "is_cc", "e_dtheta_mrad", "e_cluster_found", "vtx_true_z"])
    w, e, mc = C["window_id"].astype(int), C["energy"], C["mc_index"]
    pdg, pur, lep = np.abs(C["mc_pdg"]), C["mc_purity"], C["is_primary_lepton"]
    dom = e * pur
    r = {"events": int(len(E["window_id"])), "clusters": float(len(e) / max(1, len(E["window_id"])))}
    r["purity"] = float(dom.sum() / e.sum())
    best, tot = {}, {}
    for i in range(len(e)):
        if pdg[i] == 13:
            continue
        k = (w[i], mc[i])
        best[k] = max(best.get(k, 0.0), dom[i])
        tot[k] = tot.get(k, 0.0) + dom[i]
    r["completeness"] = float(sum(best.values()) / sum(tot.values()))
    r["f1"] = 2 * r["purity"] * r["completeness"] / (r["purity"] + r["completeness"])

    nue = {int(a) for a, f, c in zip(E["window_id"], E["flavour_true"], E["is_cc"]) if abs(f) == 12 and c}
    ep, ec = [], []
    by = {}
    for i in range(len(e)):
        if w[i] in nue and lep[i] and pdg[i] == 11:
            by.setdefault(w[i], []).append(i)
    for idx in by.values():          # the clusters the electron dominates
        lead = max(idx, key=lambda i: dom[i])
        ep.append(pur[lead]); ec.append(dom[lead] / sum(dom[i] for i in idx))
    r["e_found"] = float(len(by) / max(1, len(nue)))
    r["e_purity"] = float(np.mean(ep)) if ep else float("nan")
    r["e_completeness"] = float(np.mean(ec)) if ec else float("nan")
    ok = E["e_cluster_found"] == 1
    d, z = E["e_dtheta_mrad"][ok], E["vtx_true_z"][ok]
    q = lambda a: float(np.quantile(a, 0.68)) if len(a) else float("nan")
    r["dtheta_e_q68"] = q(d)
    # vertex detector, from the baseline layout's z (key4ship frame: MTC from 0)
    r["dtheta_e_q68_si"] = q(d[z < -200])
    r["dtheta_e_q68_mtc"] = q(d[z >= 0])
    return r


rows = {}
cols = ["clusters", "purity", "completeness", "f1", "e_found", "e_purity", "e_completeness",
        "dtheta_e_q68", "dtheta_e_q68_si", "dtheta_e_q68_mtc"]
print(f"{'label':24s}" + "".join(f"{c[:12]:>13s}" for c in cols))
for a in args:
    label, path = a.split("=", 1)
    rows[label] = evaluate(path)
    print(f"{label:24s}" + "".join(f"{rows[label][c]:13.3f}" for c in cols), flush=True)
if jout:
    json.dump(rows, open(jout, "w"), indent=1)
