"""Same events, geometry shifted by DZ along z: every column must agree, the absolute
z ones (vertex, cluster z) shifted by DZ. Usage: invariance.py a/ShipPFA.root b/ShipPFA.root DZ"""
import sys, math, ROOT
a, b, dz = sys.argv[1], sys.argv[2], float(sys.argv[3])
ZCOLS = {"vtx_true_z", "vtx_reco_z", "z"}
for tree in ("EventPFA", "Clusters3D"):
    da = ROOT.RDataFrame(tree, a).AsNumpy(); db = ROOT.RDataFrame(tree, b).AsNumpy()
    na, nb = len(next(iter(da.values()))), len(next(iter(db.values())))
    print(f"{tree}: {na} vs {nb} rows")
    if na != nb:
        continue
    worst = []
    for k in da:
        if k not in db: continue
        x, y = da[k].astype(float), db[k].astype(float)
        if k in ZCOLS: y = y - dz
        both = [(u, v) for u, v in zip(x, y) if not (math.isnan(u) and math.isnan(v))]
        nd = sum(1 for u, v in both if abs(u - v) > 1e-3 * max(1.0, abs(u)))
        md = max((abs(u - v) for u, v in both if not (math.isnan(u) or math.isnan(v))), default=0.0)
        if nd: worst.append((nd, k, md))
    worst.sort(reverse=True)
    print("  columns that differ (rows, name, max |diff|):", worst[:12] if worst else "none")
