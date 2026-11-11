"""Truth-level prototype of ShowerVariables + ClusterOnset on SND 3D clusters.

Step 1 of the ClusterOnset plan (2026-10-21): compute, per 3D cluster
(HadronicClusters, CLUE3D), shower-shape variables ported from the SiW-ECAL TB
EcalShowerVars.h and shower-start (onset) variables, in geometry-derived units
(X0 and lambda from a TGeo walk, Moliere radius of the local absorber, MIPs,
cell pitch measured from the hits), together with the cluster's dominant MC
particle, and write one row per cluster.

Usage:
  cluster_descr_study.py rows.pkl depth.json SAMPLE=pfa.root[:vtxz] ...
    SAMPLE  label stored in each row (e.g. gun_e-_5, genie)
    vtxz    true vertex z [mm] for guns; omitted -> taken from the MC (GENIE)
"""
import sys, math, json, pickle, bisect
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
from collections import defaultdict
sys.path.insert(0, str(_HERE.parent))
import numpy as np
from podio.root_io import Reader
from pfa_truth import TruthJoin
from enu_perf import summary_names, CLUSTER_COLLS

out_pkl, depth_json = sys.argv[1], sys.argv[2]
samples = []
for a in sys.argv[3:]:
    lab, rest = a.split("=", 1)
    path, _, vz = rest.partition(":")
    samples.append((lab, path, float(vz) if vz else None))

TAN_STEREO = math.tan(math.radians(5.0))
MAXEV = int(__import__("os").environ.get("MAXEV", "2000"))

# ---- geometry: depth and local absorber ------------------------------------
dj = json.load(open(depth_json))
pts = dj["z_X0_lam_mat"]
mats = dj["materials"]
Z = np.array([p[0] for p in pts]); X0c = np.array([p[1] for p in pts]); LAc = np.array([p[2] for p in pts])


def depth(z):
    return float(np.interp(z, Z, X0c)), float(np.interp(z, Z, LAc))


_rm_cache = {}


def local_rm(z, window=30.0):
    """Moliere radius of the absorber that dominates X0 in the window upstream of z."""
    key = round(z)
    if key in _rm_cache:
        return _rm_cache[key]
    i0 = bisect.bisect_left(Z, z - window); i1 = bisect.bisect_right(Z, z)
    contrib = defaultdict(float)
    for i in range(max(i0, 1), min(i1 + 1, len(pts))):
        contrib[pts[i][3]] += pts[i][1] - pts[i - 1][1]
    best = max(contrib, key=contrib.get) if contrib else None
    rm = mats[best]["RM_mm"] if best in mats else 10.0
    _rm_cache[key] = rm
    return rm


# ---- per-hit helpers --------------------------------------------------------
NVIEWS = {0: 2, 1: 1, 2: 2}   # views measuring the same layer (MTC: SciFi U/V; tiles counted apart)


def residual(det, view, p, ax):
    """1D (or 2D) transverse residual of a hit to the axis at the hit's z.
    ax = (cx, cy, cz, tx, ty); returns list of 1D residuals [mm]."""
    cx, cy, cz, tx, ty = ax
    xa = cx + tx * (p.z - cz); ya = cy + ty * (p.z - cz)
    if view == 2:
        return [p.x - xa, p.y - ya]
    if det == 0:
        return [p.x - xa] if view == 0 else [p.y - ya]
    # MTC SciFi: s_U = x - y tan a, s_V = x + y tan a, stored in position.x
    s_axis = xa - ya * TAN_STEREO if view == 0 else xa + ya * TAN_STEREO
    return [p.x - s_axis]


def coord_index(det, view, p, pitch):
    if view == 2:
        return (int(math.floor(p.x / pitch)), int(math.floor(p.y / pitch)))
    c = p.x if not (det == 0 and view == 1) else p.y
    return (int(math.floor(c / pitch)),)


pitch_samples = defaultdict(list)
PITCH = {}


def learn_pitch(lcs):
    """Cell pitch per (det, view): the smallest spacing between hit centres of a layer cluster."""
    for lc in lcs:
        k = (lc["det"], lc["view"])
        if k in PITCH:
            continue
        cs = sorted(set(round((h["p"].y if (lc["det"] == 0 and lc["view"] == 1) else h["p"].x), 4) for h in lc["hits"]))
        d = [b - a for a, b in zip(cs, cs[1:]) if b - a > 1e-3]
        if d:
            pitch_samples[k].append(min(d))
            if len(pitch_samples[k]) >= 200:
                PITCH[k] = float(np.percentile(pitch_samples[k], 10))


def pitch_of(det, view):
    k = (det, view)
    if k in PITCH:
        return PITCH[k]
    if pitch_samples.get(k):
        return float(np.percentile(pitch_samples[k], 10))
    return 1.0


# ---- the variables ----------------------------------------------------------
def describe(c3, lcs_all, own_keys, others3d, vtx_pfa, vtx_true):
    members = [lc for lc in lcs_all if lc["key"] in own_keys]
    if not members:
        return None
    p = c3.getPosition(); sp = list(c3.getShapeParameters())
    dx, dy, dz = (sp[4], sp[5], sp[6]) if len(sp) > 6 else (0.0, 0.0, 1.0)
    tx, ty = (dx / dz, dy / dz) if dz > 1e-6 else (0.0, 0.0)
    ax = (p.x, p.y, p.z, tx, ty)

    # layers of the cluster, beam ordered
    layers = defaultdict(lambda: dict(E=0.0, mips=0.0, core=0.0, nhit=defaultdict(int), z=0.0, det=0))
    hits = []
    for lc in members:
        L = layers[(lc["det"], lc["layer"])]
        L["z"] = min(L["z"], lc["z"]) if L["E"] > 0 or L["mips"] > 0 else lc["z"]; L["det"] = lc["det"]
        for h in lc["hits"]:
            res = residual(lc["det"], lc["view"], h["p"], ax)
            rm = local_rm(h["p"].z)
            L["E"] += h["E"]; L["mips"] += h["mip"]; L["nhit"][lc["view"]] += 1
            if all(abs(r) < rm for r in res):
                L["core"] += h["mip"] / NVIEWS.get(lc["det"], 1)
            hits.append((lc, h, res, rm))
    lkeys = sorted(layers, key=lambda k: layers[k]["z"])
    zs = [layers[k]["z"] for k in lkeys]
    Etot = sum(layers[k]["E"] for k in lkeys)
    if Etot <= 0:
        return None
    d0 = depth(zs[0])[0]
    dep = [depth(z)[0] - d0 for z in zs]
    Els = [layers[k]["E"] for k in lkeys]
    imax = int(np.argmax(Els))
    zbary = sum(e * d for e, d in zip(Els, dep)) / Etot
    frac3 = sum(e for e, d in zip(Els, dep) if d <= 3.0) / Etot
    miplike = np.mean([1.0 if (max(layers[k]["nhit"].values()) <= 2 and
                              layers[k]["mips"] / NVIEWS.get(layers[k]["det"], 1) <= 2.5) else 0.0
                       for k in lkeys])
    # transverse, in Moliere units
    r1, w1 = [], []
    for lc, h, res, rm in hits:
        for r in res:
            r1.append(abs(r) / rm); w1.append(h["E"] / len(res))
    r1 = np.array(r1); w1 = np.array(w1)
    rms = float(math.sqrt(np.sum(w1 * r1 ** 2) / np.sum(w1))) if np.sum(w1) > 0 else float("nan")
    o = np.argsort(r1); cw = np.cumsum(w1[o]) / np.sum(w1)
    r90 = float(r1[o][min(np.searchsorted(cw, 0.9), len(o) - 1)])
    # fractal dimension (CALICE), per (layer, view) super-cells
    fds = []
    base = set()
    for lc, h, res, rm in hits:
        base.add((lc["det"], lc["layer"], lc["view"], coord_index(lc["det"], lc["view"], h["p"], pitch_of(lc["det"], lc["view"]))))
    n1 = len(base)
    for a in (2, 4, 8, 16):
        na = len({(d, l, v, tuple(i // a for i in idx)) for d, l, v, idx in base})
        if na > 0 and n1 > 0:
            fds.append(math.log(n1 / na) / math.log(a))
    fd = (np.mean(fds) + 1.0) if fds else float("nan")

    # ---- onset: first of two consecutive dense layers (core >= DENSE MIPs) ----
    DENSE = 3.0
    onset = None
    for i in range(len(lkeys) - 1):
        if layers[lkeys[i]]["core"] >= DENSE and layers[lkeys[i + 1]]["core"] >= DENSE:
            onset = i; break
    z_on = zs[onset] if onset is not None else None

    # ---- stem: layers upstream of the onset layer (or of the first layer), over ALL
    # layer clusters; layers are compared as (det, layer), ordered by their first plane
    lay_z = {}
    for lc in lcs_all:
        k = (lc["det"], lc["layer"])
        lay_z[k] = min(lay_z.get(k, 1e9), lc["z"])
    ref_key = lkeys[onset] if onset is not None else lkeys[0]
    z_ref = lay_z.get(ref_key, zs[0])
    planes = defaultdict(float)     # (det, layer, view, z_layer) -> MIPs within the stem window
    for lc in lcs_all:
        if lay_z[(lc["det"], lc["layer"])] >= z_ref - 1e-3:
            continue
        for h in lc["hits"]:
            rm = local_rm(h["p"].z)
            res = residual(lc["det"], lc["view"], h["p"], ax)
            if all(abs(r) < 0.3 * rm for r in res):
                planes[(lc["det"], lc["layer"], lc["view"], lay_z[(lc["det"], lc["layer"])])] += h["mip"]
    # walk upstream from the reference layer, one layer at a time, allowing at most
    # MAX_SKIP empty layers (counted by layer ordinal within a detector; a detector
    # boundary counts as contiguous)
    MAX_SKIP = 2
    upstream = sorted({(k[0], k[1], k[3]) for k in planes}, key=lambda t: -t[2])
    stem_z = []
    prev = ref_key
    for det_, lay_, z in upstream:
        skip = (prev[1] - lay_ - 1) if det_ == prev[0] else 0
        if skip > MAX_SKIP:
            break
        if vtx_pfa is not None and z < vtx_pfa[2] - 1.0:
            break       # nothing of this interaction lies upstream of its vertex
        stem_z.append(z); prev = (det_, lay_)
    stem_planes = [(k, m) for k, m in planes.items() if k[3] in set(stem_z)]
    z_start = min(stem_z) if stem_z else z_ref
    stem_X0 = (depth(z_ref)[0] - depth(z_start)[0]) if stem_z else 0.0
    up = sorted(stem_planes, key=lambda km: km[0][3])[:3]
    stem_mip_first = float(np.mean([m for _, m in up])) if up else float("nan")
    stem_mip_mean = float(np.mean([m for _, m in stem_planes])) if stem_planes else float("nan")
    # dE/dx of the first planes of the start, stem or not: per plane of the start
    # layer, MIPs within 0.3 R_M
    first_planes = defaultdict(float)
    for lc in lcs_all:
        if abs(lay_z[(lc["det"], lc["layer"])] - z_start) > 1e-3:
            continue
        for h in lc["hits"]:
            rm = local_rm(h["p"].z)
            res = residual(lc["det"], lc["view"], h["p"], ax)
            if all(abs(r) < 0.3 * rm for r in res):
                first_planes[(lc["det"], lc["layer"], lc["view"])] += h["mip"]
    start_mip = float(np.median(list(first_planes.values()))) if first_planes else float("nan")

    # ---- environment at the start
    d_start = depth(z_start)
    rm_s = local_rm(z_start)
    e_env = 0.0
    for lc in lcs_all:
        if lc["key"] in own_keys or abs(depth(lc["z"])[0] - d_start[0]) > 3.0:
            continue
        for h in lc["hits"]:
            res = residual(lc["det"], lc["view"], h["p"], ax)
            if all(abs(r) < 5 * rm_s for r in res):
                e_env += h["E"]
    n_near = 0
    for o in others3d:
        op = o.getPosition(); osp = list(o.getShapeParameters())
        if o.getObjectID().index == c3.getObjectID().index:
            continue
        # other cluster's first layer z unknown here: use barycentre within +-3 X0 window via its z
        if abs(depth(op.z)[0] - d_start[0]) < 6.0 and math.hypot(op.x - (p.x + tx * (op.z - p.z)), op.y - (p.y + ty * (op.z - p.z))) < 5 * rm_s:
            n_near += 1

    def gap_and_ip(v):
        if v is None:
            return float("nan"), float("nan"), float("nan")
        vx, vy, vz = v
        gX = d_start[0] - depth(vz)[0]
        gL = d_start[1] - depth(vz)[1]
        xa = p.x + tx * (vz - p.z); ya = p.y + ty * (vz - p.z)
        return gX, gL, math.hypot(xa - vx, ya - vy)

    gXp, gLp, ipp = gap_and_ip(vtx_pfa)
    gXt, gLt, ipt = gap_and_ip(vtx_true)
    return dict(E=Etot, nlay=len(lkeys), nhit=len(hits), first_X0=depth(zs[0])[0], first_lam=depth(zs[0])[1],
                det_first=layers[lkeys[0]]["det"],
                length_X0=dep[-1], zbary_X0=zbary, max_X0=dep[imax], frac_E_first_3X0=frac3,
                mip_likeness=float(miplike), rms_RM=rms, r90_RM=r90, fractal_dimension=fd,
                e_over_nhit=Etot / max(1, len(hits)),
                has_onset=onset is not None, onset_X0=(depth(z_on)[0] - d0) if z_on is not None else float("nan"),
                n_stem_planes=len(stem_planes), stem_X0=stem_X0, stem_mip_first=stem_mip_first,
                stem_mip_mean=stem_mip_mean, start_mip=start_mip, E_env=e_env, n_near3d=n_near,
                gap_X0_pfa=gXp, gap_lam_pfa=gLp, ip_pfa=ipp, gap_X0_true=gXt, gap_lam_true=gLt, ip_true=ipt,
                theta_axis=math.atan(math.hypot(tx, ty)))


rows = []
for lab, path, vz_gun in samples:
    r = Reader(path)
    names = summary_names(r)
    ev = r.get("events")
    n = min(len(ev), MAXEV)
    for i in range(n):
        f = ev[i]
        sm = f.get("PFASummary")
        s = dict(zip(names, list(sm[0].getParameters()))) if len(sm) else {}
        tj = TruthJoin(f)
        lcs = []
        for coll in CLUSTER_COLLS:
            for lc in f.get(coll):
                sp = list(lc.getShapeParameters())
                if len(sp) < 5:
                    continue
                oid = lc.getObjectID()
                lcs.append(dict(key=(oid.collectionID, oid.index), det=lc.getType() // 10, view=lc.getType() % 10,
                                layer=int(sp[0]), z=sp[3], mips=sp[4],
                                hits=[dict(p=h.getPosition(), E=h.getEnergy(), mip=h.getEnergyError(), cell=h.getCellID())
                                      for h in lc.getHits()]))
        learn_pitch(lcs)
        had = list(f.get("HadronicClusters"))
        vtx_pfa = (s["pfa_vtx_x"], s["pfa_vtx_y"], s["pfa_vtx_z"]) if s.get("pfa_vtx_source", 0) > 0 else None
        nu = tj.neutrino()
        if vz_gun is not None:
            vtx_true = (1.0, 1.0, vz_gun)
        else:
            vtx_true = None
            for p in tj.mcs:
                if p.getGeneratorStatus() == 1:
                    v = p.getVertex(); vtx_true = (v.x, v.y, v.z); break
        lep = tj.primary_lepton()
        klass = ("gun" if nu is None else
                 "NC" if lep is None else {13: "numu CC", 11: "nue CC"}.get(abs(lep.getPDG()), "nutau CC"))
        lep_idx = tj.index_of(lep) if lep is not None else -1
        for hc in had:
            own = set()
            acc = {}
            for cl in hc.getClusters():
                oid = cl.getObjectID(); own.add((oid.collectionID, oid.index))
                for h in cl.getHits():
                    for idx, e in tj.cell_truth(h.getCellID()).items():
                        acc[idx] = acc.get(idx, 0.0) + e
            if hc.getEnergy() < 0.05:
                continue
            d = describe(hc, lcs, own, had, vtx_pfa, vtx_true)
            if d is None:
                continue
            idx, pur = tj.dominant(acc)
            pdg = tj.mcs[idx].getPDG() if (idx >= 0 and tj.mcs is not None) else 0
            gen = tj.mcs[idx].getGeneratorStatus() if idx >= 0 else -1
            d.update(sample=lab, event=i, klass=klass, pdg=pdg, purity=pur, gen=gen,
                     is_lepton=(idx == lep_idx and idx >= 0), Etrue_dom=acc.get(idx, 0.0),
                     n3d=len(had))
            rows.append(d)
        del f
    print(lab, n, "events,", sum(1 for x in rows if x["sample"] == lab), "clusters", flush=True)
pickle.dump(dict(rows=rows, pitch={str(k): v for k, v in PITCH.items()}), open(out_pkl, "wb"))
print("pitch", {k: round(v, 3) for k, v in PITCH.items()})
