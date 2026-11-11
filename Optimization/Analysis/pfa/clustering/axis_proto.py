"""Per-view axis fit of the leading 3D cluster: x(z) from X views and 2D cells, y(z) from
Y views and 2D cells, s = x -+ y tan(a) from MTC U/V. One measurement per (layer, view):
the most energetic layer cluster of the 3D cluster there (the shower core). Variants:
all layers, or only the first N X0 from the start. Prints the slope residuals
(tx - tx_true, ty - ty_true) in mrad.  Usage: axis_proto.py depth.json tx_true_mrad f.root ..."""
import sys, math, json, numpy as np
from podio.root_io import Reader
dj = json.load(open(sys.argv[1])); P = dj["z_X0_lam_mat"]
Z = np.array([p[0] for p in P]); X0 = np.array([p[1] for p in P])
TAN = math.tan(math.radians(5.0))
t_true = float(sys.argv[2]) * 1e-3
for path in sys.argv[3:]:
    ev = Reader(path).get("events")
    res = {lim: ([], []) for lim in (3.0, 6.0, 12.0, 1e9)}
    for i in range(min(500, len(ev))):
        f = ev[i]
        had = sorted(f.get("HadronicClusters"), key=lambda c: -c.getEnergy())
        if not had: del f; continue
        best = {}
        for lc in had[0].getClusters():
            k = (lc.getType(), int(lc.getShapeParameters()[0]))
            if k not in best or lc.getEnergy() > best[k].getEnergy(): best[k] = lc
        meas = []   # (z, a, b, m, w)
        for (typ, lay), lc in best.items():
            det, view = typ // 10, typ % 10
            p = lc.getPosition(); w = lc.getEnergy()
            if det == 2 and view == 2: continue          # 50 mm tiles: too coarse
            if view == 2: meas += [(p.z, 1, 0, p.x, w), (p.z, 0, 1, p.y, w)]
            elif det == 0: meas.append((p.z, 1, 0, p.x, w) if view == 0 else (p.z, 0, 1, p.y, w))
            else: meas.append((p.z, 1, -TAN if view == 0 else TAN, p.x, w))
        if len(meas) < 4: del f; continue
        z0 = min(m[0] for m in meas); d0 = np.interp(z0, Z, X0)
        for lim in res:
            M = [m for m in meas if np.interp(m[0], Z, X0) - d0 <= lim]
            if sum(1 for m in M if m[1]) < 2 or sum(1 for m in M if m[2]) < 2: continue
            A = np.array([[a, a * (z - z0), b, b * (z - z0)] for z, a, b, _, _ in M])
            y = np.array([m[3] for m in M]); W = np.sqrt(np.array([m[4] for m in M]))
            try:
                sol = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)[0]
            except Exception:
                continue
            tx, ty = sol[1], sol[3]
            tt = t_true / math.sqrt(2)          # gun at 45 deg azimuth
            res[lim][0].append((tx - tt) * 1e3); res[lim][1].append((ty - tt) * 1e3)
        del f
    print(path.split("/")[-1])
    for lim, (a, b) in res.items():
        if not a: continue
        r = np.array(a + b)
        q = np.percentile(r, [16, 50, 84])
        print(f"   first {lim:>5g} X0: N={len(a)}  slope residual median {q[1]:+6.1f} mrad, sigma68 {(q[2]-q[0])/2:5.1f} mrad")
