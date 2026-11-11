"""Where a gun particle's energy goes when it is not in its leading cluster.

For every event of a particle-gun sample and every cluster the gun particle dominates other
than its leading one (a fragment): its share of the particle's clustered energy, its start
relative to the leading cluster's start [X0], and the distance of its barycentre from the
leading cluster's axis [R_M,eff of the fragment's detector]. Energy-weighted quantiles.
Usage: fragments.py label=ShipPFA.root [...]
"""
import sys
import numpy as np
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
RM = {0: 28.3, 1: 14.4, 2: 22.3}   # baseline R_M,eff [mm]; scale only, the C++ takes it from DD4hep


def det_of(z, zsi, zmtc):
    return 0 if z < zsi else (1 if z < zmtc else 2)


for arg in sys.argv[1:]:
    lab, p = arg.split("=", 1)
    C = ROOT.RDataFrame("Clusters3D", p).AsNumpy(["window_id", "energy", "mc_index", "mc_purity", "x", "y", "z",
                                                   "axis_x", "axis_y", "axis_z", "first_X0"])
    ev = {}
    for i, w in enumerate(C["window_id"]):
        ev.setdefault(int(w), []).append(i)
    share, dX0, dRM, ws = [], [], [], []
    for idx in ev.values():
        dom = {}
        for i in idx:
            dom[C["mc_index"][i]] = dom.get(C["mc_index"][i], 0.0) + C["energy"][i] * C["mc_purity"][i]
        g = max(dom, key=dom.get)
        own = [i for i in idx if C["mc_index"][i] == g]
        tot = sum(C["energy"][i] * C["mc_purity"][i] for i in own)
        lead = max(own, key=lambda i: C["energy"][i] * C["mc_purity"][i])
        a = np.array([C["axis_x"][lead], C["axis_y"][lead], C["axis_z"][lead]])
        p0 = np.array([C["x"][lead], C["y"][lead], C["z"][lead]])
        for i in own:
            if i == lead:
                continue
            e = C["energy"][i] * C["mc_purity"][i]
            d = np.array([C["x"][i], C["y"][i], C["z"][i]]) - p0
            perp = np.linalg.norm(d - (d @ a) * a)
            share.append(e / tot); dX0.append(C["first_X0"][i] - C["first_X0"][lead])
            dRM.append(perp / RM[2 if C["z"][i] > 1670 else (1 if C["z"][i] > 1320 else 0)]); ws.append(e)
    share, dX0, dRM, ws = map(np.array, (share, dX0, dRM, ws))
    def wq(a, qs):
        o = np.argsort(a); c = np.cumsum(ws[o]) / ws.sum()
        return [a[o][np.searchsorted(c, q)] for q in qs]
    print(f"{lab:28s} fragments/event {len(share)/len(ev):.2f}  energy outside lead {np.sum(ws)/max(1,len(ev)):.3f} GeV/ev")
    print(f"   E-weighted q25/50/75: start-lead [X0] {np.round(wq(dX0,(0.25,0.5,0.75)),1)}  dist to lead axis [R_M] {np.round(wq(dRM,(0.25,0.5,0.75)),2)}")
    for lim in (1, 2, 3, 5):
        print(f"   share of fragment energy within {lim} R_M of the lead axis: {ws[dRM < lim].sum()/ws.sum():.2f}   (and starting after the lead: {ws[(dRM < lim) & (dX0 > 0)].sum()/ws.sum():.2f})")
