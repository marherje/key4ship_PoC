"""Hard versus fractional MC truth on the same particle set, with the current reco for reference.

Particle set ("Key4hep-like"): what ddsim keeps with its defaults -- the generator's final-state
particles plus the decay products of those particles (tau, pi0/eta, charm, and decays in flight
of pi/K/hyperons/mu). Everything else Geant4 creates (delta rays, bremsstrahlung, conversions,
hadronic showers, and decays happening inside a shower) is folded into the particle it descends
from. The decay bits of simulatorStatus are not filled in these samples, so a decay is
recognised from the record: the children born at the end point of an unstable particle, with no
nucleus or nucleon among them (a hadronic interaction leaves those).

Two truth definitions on that set, both from the hit contributions (energy per particle):
  hard        each measured cell belongs entirely to the particle with most energy in it
              (the Key4hep convention: SimTrackerHit.particle, dominant-contribution links);
  fractional  each cell is shared, f_k = E_k / E_cell.

Compared on: the vertex/IP oracle (straight lines through each charged primary's first NFIT
cells per view after the true vertex, robust vertex fit), the deposited energy a hard
assignment gives to the wrong particle, and the per-event tail of that error.

    truth_comparison.py <tracks_seq.edm4hep.root> <geometry.xml> [MAXEV]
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
from inventory import NEUTRINOS  # noqa: E402
from tracks_eval import MEAS, NFIT, PMIN, RCUT, points, robust_vertex  # noqa: E402

DET = {0: "HGC (SiTarget)", 1: "MGC (SiPad)", 2: "MTC (SciFi)"}
PROMPT = {15, 111, 221, 331, 223, 411, 421, 431, 4122, 4132, 4232, 4332, 441, 443}
IN_FLIGHT = {211, 321, 130, 310, 3122, 3222, 3112, 3312, 3322, 3334, 13}
NUCLEON = {2212, 2112}
TAIL = 0.10          # per-target relative energy error counted as "large"
MIN_SHARE = 0.05     # targets carrying at least this share of the event's visible energy


def target_map(mcs):
    """MC index -> index of the particle it is folded into (Key4hep-like particle set)."""
    n = len(mcs)
    cache = {}

    def is_decay(p):
        a = abs(p.getPDG())
        if a in PROMPT:
            return True
        if a not in IN_FLIGHT:
            return False
        e = p.getEndpoint()
        kids = [d for d in p.getDaughters()
                if (d.getVertex().x - e.x) ** 2 + (d.getVertex().y - e.y) ** 2
                + (d.getVertex().z - e.z) ** 2 < 1e-4]
        if not kids or len(kids) > 4:
            return False
        return not any(abs(d.getPDG()) > 1_000_000_000 or abs(d.getPDG()) in NUCLEON for d in kids)

    def target(i):
        if i in cache:
            return cache[i]
        p = mcs[i]
        par = p.getParents()
        if p.getGeneratorStatus() == 1 or len(par) == 0:
            cache[i] = i
            return i
        pi = par[0].getObjectID().index
        if not (0 <= pi < n):
            cache[i] = i
            return i
        tp = target(pi)
        # A decay product of a TARGET is a target; anything else joins its ancestor's target.
        t = i if (tp == pi and is_decay(mcs[pi])) else tp
        cache[i] = t
        return t

    return target


def from_vertex(mcs, t, target):
    """True for targets that start at the primary vertex: generator particles and the products
    of prompt decays (tau, charm, pi0...), not decays in flight further downstream."""
    p = mcs[t]
    if p.getGeneratorStatus() == 1:
        return True
    par = p.getParents()
    return len(par) > 0 and abs(par[0].getPDG()) in PROMPT and from_vertex(
        mcs, target(par[0].getObjectID().index), target)


def lines(weighted_hits, zmin):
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

    vres = {"hard": [], "fractional": []}
    ips = {"hard": [], "fractional": []}
    est = {d: collections.Counter() for d in DET.values()}
    tail = collections.Counter()
    ntarg = []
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
        target = target_map(mcs)
        hard, frac = collections.defaultdict(list), collections.defaultdict(list)
        e_true, e_hard = collections.Counter(), collections.Counter()
        for cn in MEAS:
            for h in f.get(cn):
                d = tj.cell_truth(h.getCellID())
                if not d:
                    continue
                w = collections.Counter()
                for k, e in d.items():
                    w[target(k)] += e
                tot = sum(w.values())
                if tot <= 0:
                    continue
                own = max(w, key=w.get)
                # Track points: a particle's line only uses cells it crossed ITSELF (its own
                # contribution), not those of its delta rays or shower; ownership of the cell
                # is decided on the folded particles.
                if own in d:
                    hard[own].append((h, 1.0))
                for k, e in w.items():
                    if k in d:
                        frac[k].append((h, e / tot))
                    e_true[k] += e
                e_hard[own] += tot
                det = DET.get(h.getType())
                if det:
                    est[det]["E"] += tot
                    est[det]["mixed"] += tot if len(w) > 1 else 0.0
                    est[det]["wrong"] += tot - w[own]
        ntarg.append(len(e_true))
        evis = sum(e_true.values())
        big = [k for k, e in e_true.items() if e >= MIN_SHARE * evis]
        if big:
            tail["events"] += 1
            errs = [abs(e_hard[k] - e_true[k]) / e_true[k] for k in big]
            tail["any_large"] += max(errs) > TAIL
            tail["targets"] += len(big)
            tail["targets_large"] += sum(x > TAIL for x in errs)

        ln = {"hard": [], "fractional": []}
        for t in sorted({target(i) for i in range(len(mcs))}):
            p = mcs[t]
            if abs(p.getPDG()) in NEUTRINOS or abs(p.getPDG()) == 15 or p.getCharge() == 0:
                continue
            m = p.getMomentum()
            if math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2) < PMIN or not from_vertex(mcs, t, target):
                continue
            lh, lf = lines(hard.get(t, []), vtx[2]), lines(frac.get(t, []), vtx[2])
            if len(lh) == 2:
                ln["hard"].append(lh)
            if len(lf) == 2:
                ln["fractional"].append(lf)
            if len(lh) == 2 and len(lf) == 2:
                ips["hard"].append(ip(lh, vtx))
                ips["fractional"].append(ip(lf, vtx))
        for k in ln:
            vo, _ = robust_vertex(ln[k], RCUT["SiTarget"])
            vres[k].append(None if vo is None else vo - vtx)

    print(f"{path}\nSiTarget-vertex events {nev}; particles with deposits per event: median "
          f"{np.median(ntarg):.0f}  (Key4hep-like set: generator particles + their decay products)")
    print("vertex / IP oracle (lines through the first %d cells per view of each charged primary):" % NFIT)
    for k in vres:
        ok = [x for x in vres[k] if x is not None]
        found = len(ok) / max(len(vres[k]), 1)
        a = np.array(ok)
        dz = np.abs(a[:, 2])
        x = np.array(ips[k])
        print(f"  {k:10s} vertex found {found:.2f}  within 1 mm (of all) {np.mean(dz < 1) * found:.2f}"
              f"  <5 mm {np.mean(dz < 5) * found:.2f}  s68 x/y/z {s68(a[:, 0]):.3f}/{s68(a[:, 1]):.3f}/"
              f"{s68(a[:, 2]):.2f} mm  | IP median {np.median(x):.3f} mm, < 0.5 mm {np.mean(x < 0.5):.2f}"
              f" (n={len(x)})")
    print("deposited energy in measured cells:")
    for det, s in est.items():
        if s["E"] > 0:
            print(f"  {det:15s} in cells shared by >1 particle {s['mixed'] / s['E']:.3f}"
                  f"   given to the wrong particle by the hard definition {s['wrong'] / s['E']:.3f}")
    if tail["events"]:
        print(f"per event (particles with >= {MIN_SHARE:.0%} of the visible energy): hard definition "
              f"misassigns > {TAIL:.0%} of some particle's energy in {tail['any_large'] / tail['events']:.3f}"
              f" of events; per particle {tail['targets_large'] / tail['targets']:.3f}")


if __name__ == "__main__":
    main()
