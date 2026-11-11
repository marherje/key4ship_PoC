"""Electron direction in nu_e CC, by projection and vertex detector: the reconstructed axis of the
electron's cluster against the true electron, and against the beam-axis baseline (direction = +z).
q68 of |d slope| in x and y [mrad] and of the 3D angle.
Usage: edir_proj.py label=ShipPFA.root [...]"""
import sys
import numpy as np
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
for a in sys.argv[1:]:
    lab, p = a.split("=", 1)
    C = ROOT.RDataFrame("Clusters3D", p).AsNumpy(["window_id", "energy", "mc_pdg", "is_primary_lepton", "mc_px", "mc_py", "mc_pz", "axis_x", "axis_y", "axis_z", "n_layers" if False else "energy"])
    E = ROOT.RDataFrame("EventPFA", p).AsNumpy(["window_id", "flavour_true", "is_cc", "vtx_true_z"])
    nue = {int(w): z for w, f, c, z in zip(E["window_id"], E["flavour_true"], E["is_cc"], E["vtx_true_z"]) if abs(f) == 12 and c}
    best = {}
    for i, w in enumerate(C["window_id"]):
        w = int(w)
        if w in nue and C["is_primary_lepton"][i] and abs(C["mc_pdg"][i]) == 11:
            if w not in best or C["energy"][i] > C["energy"][best[w]]:
                best[w] = i
    rows = []
    for w, i in best.items():
        tx, ty = C["mc_px"][i] / C["mc_pz"][i], C["mc_py"][i] / C["mc_pz"][i]
        az = C["axis_z"][i]
        rx, ry = (C["axis_x"][i] / az, C["axis_y"][i] / az) if az > 0 else (0.0, 0.0)
        t = np.array([tx, ty, 1.0]); r = np.array([rx, ry, 1.0])
        ang = np.arccos(min(1.0, t @ r / np.linalg.norm(t) / np.linalg.norm(r)))
        rows.append((nue[w], 1e3 * abs(rx - tx), 1e3 * abs(ry - ty), 1e3 * ang))
    R = np.array(rows)
    q = lambda m, k: np.quantile(R[m, k], 0.68) if m.sum() else float("nan")
    out = f"{lab:20s}"
    for name, m in (("Si", R[:, 0] < -200), ("SiPad", (R[:, 0] >= -200) & (R[:, 0] < 0)), ("MTC", R[:, 0] >= 0)):
        out += f" | {name} x {q(m,1):5.0f} y {q(m,2):5.0f} 3D {q(m,3):5.0f}"
    print(out)
