"""Axis of the leading 3D cluster from its hits: per (layer, view) the energy-weighted
barycentre of the hits inside a core window around the current axis, the window
shrinking 3 -> 1 -> 0.3 effective Moliere radii; least squares on x(z), y(z) (and
s = x -+ y tan a in the MTC). Also 'start->bary': from the energy-weighted position of the
first two planes to the shower barycentre.
Usage: axis_proto2.py t_true_mrad f.root ..."""
import sys, math, numpy as np
from podio.root_io import Reader
TAN = math.tan(math.radians(5.0))
RM = {0: 28.3, 1: 14.4, 2: 22.3}       # effective Moliere radii from SNDHadronicClusterer's log
t_true = float(sys.argv[1]) * 1e-3 / math.sqrt(2)
for path in sys.argv[2:]:
    ev = Reader(path).get("events")
    R = {"fit": [], "fit_first12": [], "start_bary": []}
    for i in range(min(500, len(ev))):
        f = ev[i]
        had = sorted(f.get("HadronicClusters"), key=lambda c: -c.getEnergy())
        if not had: del f; continue
        hits = []   # (det, view, layer, z, a, b, m, E)
        for lc in had[0].getClusters():
            det, view = lc.getType() // 10, lc.getType() % 10
            if det == 2 and view == 2: continue
            lay = int(lc.getShapeParameters()[0])
            for h in lc.getHits():
                p = h.getPosition(); E = h.getEnergy()
                if view == 2: hits += [(det, view, lay, p.z, 1, 0, p.x, E), (det, view, lay, p.z, 0, 1, p.y, E)]
                elif det == 0: hits.append((det, view, lay, p.z, 1, 0, p.x if view == 0 else p.y, E) if view == 0 else (det, view, lay, p.z, 0, 1, p.y, E))
                else: hits.append((det, view, lay, p.z, 1, -TAN if view == 0 else TAN, p.x, E))
        if len(hits) < 6: del f; continue
        z0 = min(h[3] for h in hits)
        c = had[0].getPosition(); sp = list(had[0].getShapeParameters())
        par = np.array([c.x - sp[4] / sp[6] * (c.z - z0), sp[4] / sp[6], c.y - sp[5] / sp[6] * (c.z - z0), sp[5] / sp[6]])

        def fit(par, zmax=1e9):
            for k in (3.0, 1.0, 0.3):
                groups = {}
                for det, view, lay, z, a, b, m, E in hits:
                    if z - z0 > zmax: continue
                    pred = a * (par[0] + par[1] * (z - z0)) + b * (par[2] + par[3] * (z - z0))
                    if abs(m - pred) > k * RM[det]: continue
                    g = groups.setdefault((det, view, lay, a, b), [0.0, 0.0, 0.0])
                    g[0] += E * m; g[1] += E; g[2] += E * z
                rows = [(a, b, g[2] / g[1], g[0] / g[1], g[1]) for (d, v, l, a, b), g in groups.items() if g[1] > 0]
                if sum(1 for r in rows if r[0]) < 2 or sum(1 for r in rows if r[1]) < 2: return None
                A = np.array([[a, a * (z - z0), b, b * (z - z0)] for a, b, z, _, _ in rows])
                y = np.array([r[3] for r in rows]); W = np.sqrt([r[4] for r in rows])
                par = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)[0]
            return par
        p1 = fit(par.copy())
        if p1 is not None: R["fit"] += [(p1[1] - t_true) * 1e3, (p1[3] - t_true) * 1e3]
        p2 = fit(par.copy(), zmax=12 * 11.0)
        if p2 is not None: R["fit_first12"] += [(p2[1] - t_true) * 1e3, (p2[3] - t_true) * 1e3]
        # start -> barycentre, per coordinate (SiTarget only: X view gives x, Y view gives y)
        if p1 is not None:
            for coord, a_ in (("x", 1), ("y", 0)):
                sel = [h for h in hits if h[0] == 0 and h[4] == a_ and h[4] + h[5] == 1]
                if not sel: continue
                zs = sorted({h[3] for h in sel})
                first = [h for h in sel if h[3] <= zs[min(1, len(zs) - 1)] + 1e-3]
                pred = lambda z: (p1[0] + p1[1] * (z - z0)) if a_ else (p1[2] + p1[3] * (z - z0))
                core = [h for h in sel if abs(h[6] - pred(h[3])) < RM[0]]
                if not first or not core: continue
                ws = sum(h[7] for h in first); zs_ = sum(h[7] * h[3] for h in first) / ws; ms = sum(h[7] * h[6] for h in first) / ws
                wb = sum(h[7] for h in core); zb = sum(h[7] * h[3] for h in core) / wb; mb = sum(h[7] * h[6] for h in core) / wb
                if zb - zs_ > 5: R["start_bary"].append(((mb - ms) / (zb - zs_) - t_true) * 1e3)
        del f
    print(path.split("/")[-1])
    for k, r in R.items():
        if r:
            q = np.percentile(r, [16, 50, 84]); print(f"   {k:12s} N={len(r)}  median {q[1]:+6.1f}  sigma68 {(q[2]-q[0])/2:5.1f} mrad")
