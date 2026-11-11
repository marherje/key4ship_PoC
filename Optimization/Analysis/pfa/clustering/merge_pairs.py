"""What separates a fragment of a 3D cluster from a cluster of another particle.

Prototype for the second stage of the SND clusterer: after a tight CLUE3D pass, which
leaves each shower as one core plus fragments, which pairs (core A, smaller cluster B)
should be merged? Reads the Clusters3D / EventPFA RNTuples written by job7.

For every cluster B and every more energetic cluster A of the same event, a pair is
"same" when both have the same dominant MC particle. The features are geometry-free
(angles, distances in Moliere radii, depths in X0):
  * ang_vtx   angle at the reconstructed vertex between A's and B's barycentres [rad]
  * d_ray_RM  distance of B's barycentre from the ray vertex -> A's barycentre [R_M,eff]
  * d_axis_RM distance of B's barycentre from A's fitted axis [R_M,eff]
  * dX0       B's first layer minus A's first layer [X0]
  * logEr     log10(E_B / E_A)

Then a greedy merge (most energetic A first) with simple cuts, scored with the
approximate purity / completeness the cluster-level truth allows (dominant energy
only; the exact numbers need cone_compare.py on the full reconstruction).

Usage: merge_pairs.py ShipPFA.root [out.json]
"""
import json, math, sys
import numpy as np
import ROOT

path = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else None
C = ROOT.RDataFrame("Clusters3D", path).AsNumpy(
    ["window_id", "energy", "mc_index", "mc_purity", "x", "y", "z", "axis_x", "axis_y",
     "axis_z", "first_X0", "first_layer", "transverse_rms_RM"])
E = ROOT.RDataFrame("EventPFA", path).AsNumpy(
    ["window_id", "vtx_reco_x", "vtx_reco_y", "vtx_reco_z", "vtx_source"])
vtx = {int(w): (x, y, z, s) for w, x, y, z, s in zip(
    E["window_id"], E["vtx_reco_x"], E["vtx_reco_y"], E["vtx_reco_z"], E["vtx_source"])}

# Effective Moliere radius by z region of the baseline (SiTarget / SiPad / MTC); the
# prototype only needs the scale, the C++ takes it per point from DD4hep.
def rm_of(z):
    return 22.3 if z > 0 else (14.4 if z > -200 else 28.3)

ev = {}
for i, w in enumerate(C["window_id"]):
    ev.setdefault(int(w), []).append(i)

pairs = []
for w, idx in ev.items():
    if w not in vtx or vtx[w][3] <= 0:
        continue
    vx, vy, vz, _ = vtx[w]
    idx = sorted(idx, key=lambda i: -C["energy"][i])
    for jb, b in enumerate(idx):
        pb = np.array([C["x"][b], C["y"][b], C["z"][b]])
        for a in idx[:jb]:
            pa = np.array([C["x"][a], C["y"][a], C["z"][a]])
            ra, rb = pa - [vx, vy, vz], pb - [vx, vy, vz]
            na, nb = np.linalg.norm(ra), np.linalg.norm(rb)
            if na <= 0 or nb <= 0:
                continue
            ang = math.acos(max(-1.0, min(1.0, ra @ rb / (na * nb))))
            ua = ra / na
            t = rb @ ua
            dray = math.sqrt(max(0.0, rb @ rb - t * t)) if t > 0 else nb
            ax = np.array([C["axis_x"][a], C["axis_y"][a], C["axis_z"][a]])
            dv = pb - pa
            s = dv @ ax
            dax = math.sqrt(max(0.0, dv @ dv - s * s))
            rm = rm_of(pb[2])
            pairs.append(dict(
                w=w, a=int(a), b=int(b),
                same=int(C["mc_index"][a] == C["mc_index"][b]),
                ang_vtx=ang, d_ray_RM=dray / rm, d_axis_RM=dax / rm,
                dX0=float(C["first_X0"][b] - C["first_X0"][a]),
                logEr=math.log10(max(1e-6, C["energy"][b] / C["energy"][a]))))


def auc(sig, bkg):
    """P(feature of a 'same' pair < feature of a 'different' pair)."""
    s, b = np.sort(sig), np.sort(bkg)
    if len(s) == 0 or len(b) == 0:
        return float("nan")
    return float(np.searchsorted(b, s, side="right").sum()) / (len(s) * len(b))
    # (fraction of different pairs with a smaller value; flipped below)


print(f"{len(pairs)} pairs, {sum(p['same'] for p in pairs)} same-particle")
for f in ["ang_vtx", "d_ray_RM", "d_axis_RM", "dX0", "logEr"]:
    s = np.array([p[f] for p in pairs if p["same"]])
    b = np.array([p[f] for p in pairs if not p["same"]])
    q = lambda a: " ".join(f"{np.quantile(a, x):7.3g}" for x in (0.1, 0.5, 0.9))
    print(f"  {f:10s} same q10/50/90 {q(s)} | diff {q(b)} | AUC(same<diff) {1 - auc(s, b):.3f}")


# --- greedy merge with cuts, scored on cluster-level truth -----------------
def score(groups):
    """Approximate purity and completeness from dominant energies."""
    pn = pd = 0.0
    best, tot = {}, {}
    for w, gs in groups.items():
        for g in gs:
            acc = {}
            e = 0.0
            for i in g:
                m = (w, int(C["mc_index"][i]))
                ed = C["energy"][i] * C["mc_purity"][i]
                acc[m] = acc.get(m, 0.0) + ed
                e += C["energy"][i]
            pn += max(acc.values()); pd += e
            for m, x in acc.items():
                best[m] = max(best.get(m, 0.0), x)
                tot[m] = tot.get(m, 0.0) + x
    return pn / pd, sum(best.values()) / sum(tot.values())


def merge(cut):
    by_ev = {}
    for p in pairs:
        by_ev.setdefault(p["w"], []).append(p)
    groups = {}
    for w, idx in ev.items():
        owner = {i: i for i in idx}
        ps = by_ev.get(w, [])
        # B in increasing energy order joins its best compatible A (smallest angle)
        cand = {}
        for p in ps:
            if cut(p):
                if p["b"] not in cand or p["ang_vtx"] < cand[p["b"]]["ang_vtx"]:
                    cand[p["b"]] = p
        def root(i):
            while owner[i] != i:
                i = owner[i]
            return i
        for b, p in cand.items():
            owner[b] = root(p["a"])
        gs = {}
        for i in idx:
            gs.setdefault(root(i), []).append(i)
        groups[w] = list(gs.values())
    return score(groups)


rows = []
p0, c0 = merge(lambda p: False)
print(f"\nno merge           purity {p0:.3f} completeness {c0:.3f} F1 {2*p0*c0/(p0+c0):.3f}")
for amax in (0.02, 0.05, 0.1, 0.2):
    for dmax in (1, 2, 4, 8):
        for dx0 in (-1e9, -2.0, 0.0):
            cut = lambda p, a=amax, d=dmax, x=dx0: (p["ang_vtx"] < a and p["d_ray_RM"] < d
                                                    and p["dX0"] > x)
            pu, co = merge(cut)
            f1 = 2 * pu * co / (pu + co)
            rows.append(dict(ang=amax, dray=dmax, dX0=dx0, purity=pu, completeness=co, f1=f1))
for r in sorted(rows, key=lambda r: -r["f1"])[:12]:
    print(f"  ang<{r['ang']:<5} d_ray<{r['dray']:<3} dX0>{r['dX0']:<6g} purity {r['purity']:.3f} "
          f"completeness {r['completeness']:.3f} F1 {r['f1']:.3f}")
if out:
    json.dump(dict(base=[p0, c0], rows=rows), open(out, "w"), indent=1)
