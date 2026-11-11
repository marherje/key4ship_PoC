"""SiTarget tracking measured on each particle's OWN hits, for the vertex.

tracks_eval.py folds Geant4 secondaries onto their visible primary (right for "is this particle
seen", what the PFA needs). For a vertex it is too lenient: in KEEP_ALL samples most SiTarget
tracks credited to a primary are its interaction products, conversions or delta rays, which do
not point at the primary vertex. Here, for the charged primaries and tau daughters (p > PMIN)
of events whose vertex is in the SiTarget, a track counts for a particle when
  own    >= 50 % of its SiTarget hits carry a deposit of that particle itself;
  head   its first 3 hits in BOTH views carry it (what a vertex is built from);
and, for the "own" tracks, the impact parameter at the true vertex of the straight lines
through the first 3 hits per view (tracks_eval.lines_of), against the same lines through the
particle's own measurements (the oracle). Binned in the SiTarget planes the particle itself
crossed.

    own_hit_eff.py <tracks_seq.edm4hep.root> [MAXEV]   env: PMIN (0.5 GeV), ZMIN/ZMAX (SiTarget, mm)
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
from pfa_truth import TruthJoin  # noqa: E402
from tracks_eval import lines_of  # noqa: E402

PMIN = float(os.environ.get("PMIN", "0.5"))
ZMIN, ZMAX = float(os.environ.get("ZMIN", "0")), float(os.environ.get("ZMAX", "1320"))
BINS = [(0, 8), (8, 16), (16, 40), (40, 10 ** 6)]


def ip(ln, v):
    return math.sqrt(sum(((a + b * v[2]) - v[k]) ** 2 for k, (b, a) in ln.items()))


def main():
    path = sys.argv[1]
    maxev = int(sys.argv[2]) if len(sys.argv) > 2 else -1
    rows, ips, ips_o = [], [], []
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == maxev:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        vv = [p for p in mcs if p.getGeneratorStatus() == 1][0].getVertex()
        v = (vv.x, vv.y, vv.z)
        if not (ZMIN <= v[2] <= ZMAX):
            continue
        planes, own_meas = collections.defaultdict(set), collections.defaultdict(list)
        for h in f.get("SiTargetMeasurements"):
            for k in tj.cell_truth(h.getCellID()):
                planes[k].add(round(h.getPosition().z, 1))
                own_meas[k].append(h)
        own, head, own_lines = set(), set(), {}
        for cn in ("SiTargetTracks", "GlobalTracks"):
            for t in f.get(cn):
                hs = [h for h in t.getTrackerHits() if h.getType() == 0]
                if not hs:
                    continue
                c = collections.Counter(k for h in hs for k in tj.cell_truth(h.getCellID()))
                for k, n in c.items():
                    if n >= 0.5 * len(hs) and k not in own:
                        own.add(k)
                        own_lines[k] = lines_of(hs)
                heads = []
                for vw in (0, 1):
                    hv = sorted((h for h in hs if ((h.getCellID() >> 20) & 1) == vw),
                                key=lambda h: h.getPosition().z)[:3]
                    heads.append(set.intersection(*[set(tj.cell_truth(h.getCellID())) for h in hv])
                                 if len(hv) == 3 else set())
                head |= heads[0] & heads[1]
        for k, p in enumerate(mcs):
            if p.getCharge() == 0 or abs(p.getPDG()) == 15:
                continue
            if not (p.getGeneratorStatus() == 1
                    or (len(p.getParents()) and abs(p.getParents()[0].getPDG()) == 15)):
                continue
            m = p.getMomentum()
            if math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2) < PMIN:
                continue
            rows.append((len(planes.get(k, ())), k in own, k in head))
            if k in own and len(own_lines[k]) == 2:
                lo = lines_of(own_meas.get(k, []), v[2])
                if len(lo) == 2:
                    ips.append(ip(own_lines[k], v))
                    ips_o.append(ip(lo, v))
    rows = np.array(rows, dtype=float)
    print(f"{path}\ncharged primaries + tau daughters, SiTarget vertex, p > {PMIN} GeV: {len(rows)}")
    for lo, hi in BINS:
        s = (rows[:, 0] >= lo) & (rows[:, 0] < hi)
        lab = f"{lo}-{hi}" if hi < 10 ** 6 else f">={lo}"
        print(f"  own planes {lab:>6s}  n={int(s.sum()):5d}  own-track {rows[s, 1].mean():.3f}"
              f"  own head {rows[s, 2].mean():.3f}")
    if ips:
        q = lambda x: " ".join(f"{np.quantile(x, a):.3f}" for a in (0.25, 0.5, 0.75, 0.9))
        print(f"  IP at the true vertex, own tracks (n={len(ips)}), quartiles/p90 [mm]: reco {q(ips)}"
              f"  oracle {q(ips_o)}  reco < 0.5 mm {np.mean(np.array(ips) < 0.5):.2f}")


if __name__ == "__main__":
    main()
