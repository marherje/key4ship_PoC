"""What an ideal hit-to-particle assignment allows, hard versus fractional.

tracks_eval.py's `oracle` vertex gives every measurement to its DOMINANT contributor (most
energy) -- an ideal HARD assignment. A strip or pad crossed by several particles then
belongs to one of them only, so even that oracle has a ceiling set by mixed hits. Here the
same oracle is built twice on the same events:

  hard        each measurement to its dominant particle (= tracks_eval's oracle);
  fractional  each measurement to EVERY particle that deposited in it, weighted by its
              energy fraction f = E_k / E_cell (the exact Geant4 sharing).

and compared on what the vertex needs (straight lines through each charged particle's first
NFIT points per view after the true vertex -> impact parameter and robust vertex), plus the
energy view of the same question: the share of deposited energy that sits in cells with more
than one (folded) particle, and the share a hard assignment hands to the wrong particle.
The current reconstruction numbers come from tracks_eval.py / own_hit_eff.py on the same file.

    assignment_ceiling.py <tracks_seq.edm4hep.root> <geometry.xml> [MAXEV]
"""
import collections
import math
import os
import sys

import numpy as np
from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "../../../../simulation/geometry"))
from pfa_truth import TruthJoin  # noqa: E402
from inventory import truth_map, NEUTRINOS  # noqa: E402
from tracks_eval import MEAS, NFIT, PMIN, RCUT, points, robust_vertex  # noqa: E402

DET = {0: "SiTarget", 1: "SiPad", 2: "MTC"}


def lines(weighted_hits, zmin):
    """{view: (slope, intercept)} through the first NFIT points per view after zmin, weighted."""
    pts = {0: [], 1: []}
    for h, w in weighted_hits:
        for v, z, u in points(h):
            if z >= zmin and w > 0:
                pts[v].append((z, u, w))
    out = {}
    for v, pp in pts.items():
        pp = sorted(pp)[:NFIT]
        if len(pp) >= 2 and pp[-1][0] - pp[0][0] > 1e-3:
            z, u, w = np.array(pp).T
            b, a = np.polyfit(z, u, 1, w=np.sqrt(w))
            out[v] = (b, a)
    return out


def ip(ln, v):
    return math.sqrt(sum(((a + b * v[2]) - v[k]) ** 2 for k, (b, a) in ln.items()))


def s68(x):
    return (np.quantile(x, 0.84) - np.quantile(x, 0.16)) / 2 if len(x) > 2 else float("nan")


def main():
    path, compact = sys.argv[1:3]
    maxev = int(sys.argv[3]) if len(sys.argv) > 3 else -1
    from parse_geometry import SNDGeometry
    c = SNDGeometry(compact).constants
    zs0 = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    zs1 = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2

    vtx_res = {"hard": [], "fractional": []}       # per event: offset or None
    ips = {"hard": [], "fractional": []}           # per particle with lines in both
    hitstat = collections.Counter()                # per candidate particle's cells
    estat = {d: collections.Counter() for d in DET.values()}
    nev = 0
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == maxev:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        v0 = [p for p in mcs if p.getGeneratorStatus() == 1][0].getVertex()
        vtx = np.array([v0.x, v0.y, v0.z])
        if not (zs0 <= vtx[2] <= zs1):
            continue
        nev += 1
        truth_of = truth_map(mcs)

        hard, frac = collections.defaultdict(list), collections.defaultdict(list)
        cellsets = collections.defaultdict(list)          # raw particle -> [(z, view, dominant?, shared?)]
        for cn in MEAS:
            for h in f.get(cn):
                d = tj.cell_truth(h.getCellID())
                if not d:
                    continue
                tot = sum(d.values())
                dom = max(d, key=d.get)
                hard[dom].append((h, 1.0))
                for k, e in d.items():
                    frac[k].append((h, e / tot if tot > 0 else 0.0))
                    view = points(h)[0][0] if points(h) else -1
                    cellsets[k].append((h.getPosition().z, view, k == dom, len(d) > 1))
                # Energy, on the folded (visible) particles the PFA targets.
                fold = collections.Counter()
                for k, e in d.items():
                    fold[truth_of(k)] += e
                det = DET.get(h.getType())
                if det and tot > 0:
                    estat[det]["n"] += 1
                    estat[det]["E"] += tot
                    if len(fold) > 1:
                        estat[det]["E_shared"] += tot
                    estat[det]["E_wrong_hard"] += tot - max(fold.values())
                    # The same with every Geant4 particle as its own target (no folding).
                    if len(d) > 1:
                        estat[det]["E_shared_raw"] += tot
                    estat[det]["E_wrong_hard_raw"] += tot - d[dom]

        cand = sorted({truth_of(i) for i in range(len(mcs)) if mcs[i].getGeneratorStatus() == 1
                       or (len(mcs[i].getParents()) and abs(mcs[i].getParents()[0].getPDG()) == 15)})
        ln = {"hard": [], "fractional": []}
        for t in cand:
            p = mcs[t]
            if abs(p.getPDG()) in NEUTRINOS or abs(p.getPDG()) == 15 or p.getCharge() == 0:
                continue
            m = p.getMomentum()
            if math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2) < PMIN:
                continue
            # Its own cells: how many are mixed, and how many a hard assignment takes away;
            # also for the first NFIT cells per view after the vertex (what the vertex uses).
            cs = sorted(x for x in cellsets.get(t, []) if x[0] >= vtx[2])
            first = {0: 0, 1: 0}
            for _z, vw, isdom, shared in cs:
                hitstat["cells"] += 1
                hitstat["shared"] += shared
                hitstat["lost_hard"] += not isdom
                if vw in first and first[vw] < NFIT:
                    first[vw] += 1
                    hitstat["head_cells"] += 1
                    hitstat["head_shared"] += shared
                    hitstat["head_lost_hard"] += not isdom
            lh = lines(hard.get(t, []), vtx[2])
            lf = lines(frac.get(t, []), vtx[2])
            if len(lh) == 2:
                ln["hard"].append(lh)
            if len(lf) == 2:
                ln["fractional"].append(lf)
            if len(lh) == 2 and len(lf) == 2:
                ips["hard"].append(ip(lh, vtx))
                ips["fractional"].append(ip(lf, vtx))
        for k in ln:
            vo, _ = robust_vertex(ln[k], RCUT["SiTarget"])
            vtx_res[k].append(None if vo is None else vo - vtx)

    print(f"{path}\nSiTarget-vertex events: {nev}   (NFIT {NFIT}, p > {PMIN} GeV, charged)")
    print("cells of the charged primaries/tau daughters (downstream of the vertex):")
    hc = max(hitstat["cells"], 1)
    hh = max(hitstat["head_cells"], 1)
    print(f"  all cells   n={hitstat['cells']:7d}  mixed {hitstat['shared'] / hc:.3f}"
          f"  lost to a hard assignment {hitstat['lost_hard'] / hc:.3f}")
    print(f"  first {NFIT}/view n={hitstat['head_cells']:7d}  mixed {hitstat['head_shared'] / hh:.3f}"
          f"  lost to a hard assignment {hitstat['head_lost_hard'] / hh:.3f}")
    print("vertex (robust fit of the oracle lines) - true vertex [mm]:")
    for k, r in vtx_res.items():
        ok = [x for x in r if x is not None]
        found = len(ok) / max(len(r), 1)
        if not ok:
            continue
        a = np.array(ok)
        dz = np.abs(a[:, 2])
        print(f"  {k:10s} found {found:.2f}  s68 dz {s68(a[:, 2]):5.2f} dx {s68(a[:, 0]):5.2f}"
              f" dy {s68(a[:, 1]):5.2f}  |dz|<1 of found {np.mean(dz < 1):.2f}"
              f"  of all {np.mean(dz < 1) * found:.2f}  <5 of all {np.mean(dz < 5) * found:.2f}")
    if ips["hard"]:
        q = lambda x: " ".join(f"{np.quantile(x, a):.3f}" for a in (0.25, 0.5, 0.75, 0.9))
        for k, x in ips.items():
            print(f"  IP at the true vertex ({k}, n={len(x)}) quartiles/p90 [mm]: {q(x)}"
                  f"  < 0.5 mm {np.mean(np.array(x) < 0.5):.2f}")
    print("deposited energy in measured cells (folded = visible particles the PFA targets; raw = every Geant4 particle):")
    for det, s in estat.items():
        if s["E"] > 0:
            print(f"  {det:8s} measurements {s['n']:8d}  folded: mixed {s['E_shared'] / s['E']:.3f}"
                  f" wrong-if-hard {s['E_wrong_hard'] / s['E']:.3f}   raw Geant4: mixed"
                  f" {s['E_shared_raw'] / s['E']:.3f} wrong-if-hard {s['E_wrong_hard_raw'] / s['E']:.3f}")


if __name__ == "__main__":
    main()
