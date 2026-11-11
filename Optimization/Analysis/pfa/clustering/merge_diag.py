"""Which clusters does NuCLUE's axis merge join, and should it? (GENIE truth)

Emulates the axis merge (SNDNuClue.h, step 5c: a cluster starting >= MinDepth X0 after a larger
one, inside the cone of radius R R_M,eff + tan(cone) * dz around its axis) on the clusters of a
NuCLUE run WITHOUT the merge (Clusters3D of job7), and classifies each candidate merge with the
truth: right when both clusters have the same dominant primary, wrong otherwise. For the wrong
ones: which primaries (PDG of the fragment's and the leader's), the fragment's energy, and the
geometry of the vertex veto (distance of the fragment's axis to the vertex, dV, and to the
leader's start, dA, in mm).

With the EM/hadron classifier (classifier_em_hadron.json) it also scores type-aware rules:
only a hadron-classified leader absorbs fragments, and track-like (MIP) fragments are never merged.

Usage: merge_diag.py ShipPFA_<NuCLUE without axis merge>.root [R cone mindepth]
"""
import json, os
import collections, math, sys
import numpy as np
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
p = sys.argv[1]
R, CONE, MIND = (float(x) for x in (sys.argv[2:5] if len(sys.argv) > 4 else (3, 0.3, 3)))
RM = {0: 28.3, 1: 14.4, 2: 22.3}   # baseline R_M,eff [mm]; the scale only
CLF = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "classifier_em_hadron.json")))
C = ROOT.RDataFrame("Clusters3D", p).AsNumpy(["window_id", "energy", "mc_index", "mc_pdg", "mc_purity", "x", "y",
                                              "z", "axis_x", "axis_y", "axis_z", "first_X0"] + CLF["variables"])
zv = sum(((np.nan_to_num(C[v]) - m) / sc) * c for v, m, sc, c in zip(CLF["variables"], CLF["mean"], CLF["scale"], CLF["coef"]))
PEM = 1.0 / (1.0 + np.exp(-(zv + CLF["intercept"])))
MIP = np.nan_to_num(C["mip_likeness"])
E = ROOT.RDataFrame("EventPFA", p).AsNumpy(["window_id", "vtx_reco_x", "vtx_reco_y", "vtx_reco_z", "vtx_source"])
vtx = {int(w): (x, y, z, s > 0) for w, x, y, z, s in zip(E["window_id"], E["vtx_reco_x"], E["vtx_reco_y"],
                                                          E["vtx_reco_z"], E["vtx_source"])}
ev = collections.defaultdict(list)
for i, w in enumerate(C["window_id"]):
    ev[int(w)].append(i)
zsi, zmtc = 1320.0, 1671.0


def det(z):
    return 0 if z < zsi else (1 if z < zmtc else 2)


rows = []
for w, idx in ev.items():
    idx = sorted(idx, key=lambda i: -C["energy"][i])
    vx, vy, vz, vok = vtx.get(w, (0, 0, 0, False))
    for kb, b in enumerate(idx):
        best = None
        for a in idx[:kb]:
            if C["first_X0"][b] < C["first_X0"][a] + MIND:
                continue
            ta = (C["axis_x"][a] / C["axis_z"][a], C["axis_y"][a] / C["axis_z"][a]) if C["axis_z"][a] > 0 else (0, 0)
            dz = C["z"][b] - C["z"][a]
            d = math.hypot(C["x"][b] - C["x"][a] - ta[0] * dz, C["y"][b] - C["y"][a] - ta[1] * dz)
            reach = R * RM[det(C["z"][b])] + math.tan(CONE) * max(0.0, dz)   # start ~ barycentre here
            if d < reach and (best is None or d < best[1]):
                best = (a, d)
        if best is None:
            continue
        a = best[0]
        tb = (C["axis_x"][b] / C["axis_z"][b], C["axis_y"][b] / C["axis_z"][b]) if C["axis_z"][b] > 0 else (0, 0)
        dV = math.hypot(C["x"][b] + tb[0] * (vz - C["z"][b]) - vx, C["y"][b] + tb[1] * (vz - C["z"][b]) - vy) if vok else np.nan
        rows.append(dict(pem_a=PEM[a], pem_b=PEM[b], mip_b=MIP[b], right=C["mc_index"][a] == C["mc_index"][b], pa=abs(int(C["mc_pdg"][a])),
                         pb=abs(int(C["mc_pdg"][b])), eb=C["energy"][b], ea=C["energy"][a], dV=dV,
                         zb=C["z"][b], dX0=C["first_X0"][b] - C["first_X0"][a]))
right = [r for r in rows if r["right"]]; wrong = [r for r in rows if not r["right"]]
ew = sum(r["eb"] for r in wrong); er = sum(r["eb"] for r in right)
print(f"candidate merges: {len(rows)} ({len(rows)/len(ev):.2f}/event); right {len(right)} ({er:.0f} GeV), wrong {len(wrong)} ({ew:.0f} GeV)")
name = {11: "e", 13: "mu", 22: "gamma", 111: "pi0", 211: "pi+-", 2212: "p", 2112: "n", 321: "K+-", 130: "K0L", 310: "K0S", 3122: "Lambda"}
pairs = collections.Counter()
for r in wrong:
    pairs[(name.get(r["pb"], str(r["pb"])), name.get(r["pa"], str(r["pa"])))] += r["eb"]
print("wrong merges by (fragment's primary -> leader's primary), share of wrongly merged energy:")
for (b, a), e in pairs.most_common(10):
    print(f"   {b:7s} -> {a:7s} {e / ew:.3f}")
for lab, rs in (("right", right), ("wrong", wrong)):
    eb = np.array([r["eb"] for r in rs]); dv = np.array([r["dV"] for r in rs]); dx = np.array([r["dX0"] for r in rs])
    print(f"{lab}: fragment E q25/50/75 {np.nanpercentile(eb,[25,50,75]).round(2)} GeV; dV q25/50/75 "
          f"{np.nanpercentile(dv,[25,50,75]).round(0)} mm; start offset {np.nanpercentile(dx,[25,50,75]).round(1)} X0")

print("type-aware rules (energy merged right / wrong, GeV):")
for lab, ok in (("no rule", lambda r: True),
                ("leader hadronic", lambda r: r["pem_a"] < 0.5),
                ("leader hadronic, fragment not MIP-like (<0.5)", lambda r: r["pem_a"] < 0.5 and r["mip_b"] < 0.5),
                ("leader hadronic, fragment not MIP-like (<0.3)", lambda r: r["pem_a"] < 0.5 and r["mip_b"] < 0.3)):
    er_ = sum(r["eb"] for r in right if ok(r)); ew_ = sum(r["eb"] for r in wrong if ok(r))
    print(f"   {lab:48s} right {er_:7.0f}  wrong {ew_:7.0f}  (wrong share {ew_/max(1e-9, er_+ew_):.2f})")
