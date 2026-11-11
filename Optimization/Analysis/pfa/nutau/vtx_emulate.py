"""The tracker's vertex search (ACTSSequentialTracker PHASE 4.5, vtx::find) replayed in Python on
the lines it was given, so that error models and cuts can be compared without rebuilding.

    vtx_emulate.py <compact> <lines.log> <tracks.edm4hep.root> [MAXEV]

<lines.log>: the tracker's DEBUG "[vtxline]" dump (job4 with SEQ_OutputLevel=2 SEQ_VertexFinding=1).
The truth vertex is that of the first generator-status-1 particle, as in tracks_eval.py; only
events with it in the SiTarget are scored. Coordinates are ACTS global: x = beam (DD4hep z),
y = DD4hep y, z = DD4hep x.

Per configuration: found fraction, |dx| < 1 mm and < 5 mm (beam coordinate, all events
counted), s68 of dx and of the transverse residuals; "reach" is the fraction of events with
at least two lines passing within 0.5 mm of the truth vertex and starting downstream of it,
the most any search on these lines can do at that precision.
"""
import os
import re
import sys

import numpy as np
from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../../../simulation/geometry"))
from parse_geometry import SNDGeometry  # noqa: E402
from tracks_eval import s68  # noqa: E402


def read_lines(path):
    L = {}
    for ln in open(path):
        if "[vtxline]" not in ln:
            continue
        d = dict(re.findall(r"(\w+)=(\S+)", ln.split("[vtxline]")[1]))
        L.setdefault(int(d["evt"]), []).append({k: float(v) for k, v in d.items()})
    return {e: {k: np.array([l[k] for l in ls]) for k in ls[0]} for e, ls in L.items()}


def chi2(L, v, cfg):
    """chi2 (2 dof) of every line at the point v, with cfg's error model."""
    s = np.maximum(0.0, L["x0"] - v[0])
    dx = v[0] - L["x0"]
    ry = v[1] - (L["y0"] + L["ty"] * dx)
    rz = v[2] - (L["z0"] + L["tz"] * dx)
    vp = L["varPos"] + cfg["floor"] ** 2 + cfg["ms"] ** 2 * s ** 3 / 3
    return ry ** 2 / (vp + s * s * L["varTy"]) + rz ** 2 / (vp + s * s * L["varTz"])


def fit(L, m, v, cfg, it=3):
    for _ in range(it):
        s = np.maximum(0.0, L["x0"][m] - v[0])
        vp = L["varPos"][m] + cfg["floor"] ** 2 + cfg["ms"] ** 2 * s ** 3 / 3
        sy, sz = vp + s * s * L["varTy"][m], vp + s * s * L["varTz"][m]
        ty, tz = L["ty"][m], L["tz"][m]
        A = np.zeros((3, 3))
        b = np.zeros(3)
        for g, sig, c in ((np.stack([-ty, np.ones_like(ty), np.zeros_like(ty)], 1), sy,
                           L["y0"][m] - ty * L["x0"][m]),
                          (np.stack([-tz, np.zeros_like(tz), np.ones_like(tz)], 1), sz,
                           L["z0"][m] - tz * L["x0"][m])):
            A += (g / sig[:, None]).T @ g
            b += (g * (c / sig)[:, None]).sum(0)
        if abs(np.linalg.det(A)) < 1e-12:
            return None
        cov = np.linalg.inv(A)
        if not cov[0, 0] > 0 or np.sqrt(cov[0, 0]) > cfg["gap"]:
            return None
        v = cov @ b
    return v


def find(L, pitch, cfg):
    """vtx::find: every free pair seeds, gathers compatible free lines, best = most lines,
    then most upstream (or lowest chi2 per line with cfg['rank'] == 'chi2')."""
    n = len(L["x0"])
    gap, tol = cfg["gapL"] * pitch, 0.5 * pitch
    cfg = dict(cfg, gap=gap)
    taken = np.zeros(n, bool)
    out = []
    while len(out) < 1:   # only the primary is scored
        best = None
        for i in range(n):
            if taken[i]:
                continue
            for j in range(i + 1, n):
                if taken[j]:
                    continue
                m = np.array([i, j])
                v = np.array([min(L["x0"][i], L["x0"][j]), 0.5 * (L["y0"][i] + L["y0"][j]),
                              0.5 * (L["z0"][i] + L["z0"][j])])
                v = fit(L, m, v, cfg)
                if v is None:
                    continue
                for _ in range(3):
                    ok = (~taken & (L["x0"] >= v[0] - tol) & (L["x0"] <= v[0] + gap)
                          & (chi2(L, v, cfg) <= cfg["chi2"]))
                    mem = np.flatnonzero(ok)
                    if len(mem) < 2:
                        break
                    if np.array_equal(mem, m):
                        break
                    w = fit(L, mem, v, cfg)
                    if w is None:
                        break
                    m, v = mem, w
                if not ((L["x0"][m] >= v[0] - tol).all() and (L["x0"][m] <= v[0] + gap).all()
                        and (chi2(L, v, cfg)[m] <= cfg["chi2"]).all()):
                    continue
                key = (len(m), -v[0]) if cfg["rank"] == "up" else (len(m), -chi2(L, v, cfg)[m].mean())
                if best is None or key > best[0]:
                    best = (key, v, m)
        if best is None:
            break
        taken[best[2]] = True
        out.append(best[1])
    return out


def main():
    compact, log, root = sys.argv[1:4]
    maxev = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    c = SNDGeometry(compact).constants
    zlo = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    zhi = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2
    lines = read_lines(log)
    truth = {}
    for i, f in enumerate(Reader(root).get("events")):
        if i == maxev:
            break
        for p in f.get("MCParticles"):
            if p.getGeneratorStatus() == 1:
                v = p.getVertex()
                truth[i] = np.array([v.z, v.y, v.x])
                break
    evs = [e for e, t in truth.items() if zlo <= t[0] <= zhi]
    reach = {0.5: 0, 1.0: 0, 2.0: 0}
    for e in evs:
        if e not in lines:
            continue
        L, t = lines[e], truth[e]
        s = L["x0"] - t[0]
        r = np.hypot(t[1] - L["y0"] + L["ty"] * s, t[2] - L["z0"] + L["tz"] * s)
        for rc in reach:
            reach[rc] += np.sum((r < rc) & (s >= -1)) >= 2
    print(f"SiTarget-vertex events {len(evs)}, with >= 2 lines {sum(e in lines for e in evs)}, reach "
          f"(>= 2 lines within r of it): " + ", ".join(f"{rc} mm {n / len(evs):.3f}" for rc, n in reach.items()))
    grid = [dict(floor=fl, ms=ms, chi2=ch, gapL=g, rank=rk)
            for fl, ms, ch, g, rk in [
                (0.0, 0.0, 9, 3, "up"),      # as compiled
                (0.1, 0.0, 9, 3, "up"), (0.2, 0.0, 9, 3, "up"), (0.3, 0.0, 9, 3, "up"),
                (0.5, 0.0, 9, 3, "up"), (1.0, 0.0, 9, 3, "up"),
                (0.3, 0.0, 4, 3, "up"), (0.3, 0.0, 16, 3, "up"), (0.5, 0.0, 4, 3, "up"),
                (0.3, 0.0, 9, 1, "up"), (0.3, 0.0, 9, 2, "up"), (0.3, 0.0, 9, 6, "up"),
                (0.3, 0.004, 9, 3, "up"), (0.3, 0.0, 9, 3, "chi2"), (0.5, 0.0, 9, 3, "chi2")]]
    print(f"{'floor':>5s} {'ms':>6s} {'chi2':>4s} {'gapL':>4s} {'rank':>4s} | {'found':>5s} "
          f"{'|dx|<1':>6s} {'<5':>5s} {'s68dx':>6s} {'s68dy':>6s} {'s68dz':>6s}")
    for cfg in grid:
        d = []
        for e in evs:
            if e not in lines or len(lines[e]["x0"]) < 2:
                continue
            v = find(lines[e], lines[e]["pitch"][0], cfg)
            if v:
                d.append(v[0] - truth[e])
        d = np.array(d).reshape(-1, 3)
        N = len(evs)
        print(f"{cfg['floor']:5.2f} {cfg['ms']:6.3f} {cfg['chi2']:4.0f} {cfg['gapL']:4.0f} {cfg['rank']:>4s} | "
              f"{len(d) / N:5.2f} {np.sum(np.abs(d[:, 0]) < 1) / N:6.2f} {np.sum(np.abs(d[:, 0]) < 5) / N:5.2f} "
              f"{s68(d[:, 0]):6.2f} {s68(d[:, 1]):6.2f} {s68(d[:, 2]):6.2f}", flush=True)


if __name__ == "__main__":
    main()
