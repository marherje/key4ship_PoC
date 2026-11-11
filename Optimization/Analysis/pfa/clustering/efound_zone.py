"""Electron-cluster finding and direction in nu_e CC by vertex detector (baseline z frame).
Usage: efound_zone.py label=ShipPFA.root [...]"""
import sys
import numpy as np
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
for a in sys.argv[1:]:
    lab, p = a.split("=", 1)
    E = ROOT.RDataFrame("EventPFA", p).AsNumpy(["flavour_true", "is_cc", "e_cluster_found", "e_dtheta_mrad", "vtx_true_z", "e_E_true"])
    sel = (np.abs(E["flavour_true"]) == 12) & (E["is_cc"] == 1)
    z, f, d, ee = E["vtx_true_z"][sel], E["e_cluster_found"][sel] == 1, E["e_dtheta_mrad"][sel], E["e_E_true"][sel]
    out = f"{lab:22s}"
    for name, m in (("Si", z < -200), ("SiPad", (z >= -200) & (z < 0)), ("MTC", z >= 0), ("E<20", ee < 20), ("E>=20", ee >= 20)):
        q = np.quantile(d[m & f], 0.68) if (m & f).sum() else float("nan")
        out += f"  {name} n={m.sum():3d} found={f[m].mean():.3f} q68={q:6.1f}"
    print(out)
