"""How much a perfect X/Y view pairing could gain in the SiTarget tracking.

The projective SiTarget tracking follows each strip view on its own and then pairs
X-view tracks with Y-view tracks (ACTSSequentialTracker projectiveCandidates:
layer-set Jaccard + SiPad confirmation). A wrong pairing is the strip "ghost"
problem at track level: the X half of one particle glued to the Y half of another.
This measures it on written tracks, before anyone builds a better pairer (e.g. a
GNN), as the gate on whether that is worth doing.

Per written SiTarget track (SiTargetTracks + GlobalTracks, deduplicated by hit set),
each view's hits get a dominant MC particle if one holds >= 50 % of them:
  matched    X and Y halves dominated by the same particle;
  mispaired  both halves dominated, by different particles (a ghost pairing);
  impure     at least one half has no 50 % owner (a following problem, not pairing).

Per charged primary / tau daughter (p > PMIN, true vertex in the SiTarget):
  correct      some track has both halves owned by it;
  recoverable  its X half owns one track and its Y half owns another, but no track
               has both: a perfect pairing could make it  -> the oracle's gain;
  one view     only one of its views owns any track.
Caveat: view tracks that found no partner are never written, so `recoverable` is a
LOWER bound on what perfect pairing gives (those would add to it).

    pairing_oracle.py <tracks_seq.edm4hep.root> [MAXEV]   env: PMIN (0.5 GeV), ZMIN/ZMAX (mm)
    FOLD=k4: count particles as in Table 1 (truth_comparison.target_map: generator particles plus
    their decay products, every other Geant4 secondary folded into its ancestor); default: every
    Geant4 particle on its own.
"""
import collections
import math
import os
import sys

import numpy as np
from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from pfa_truth import TruthJoin  # noqa: E402

PMIN = float(os.environ.get("PMIN", "0.5"))
ZMIN, ZMAX = float(os.environ.get("ZMIN", "0")), float(os.environ.get("ZMAX", "1320"))
BINS = [(0, 8), (8, 16), (16, 40), (40, 10 ** 6)]


def view_of(hit):
    return (hit.getCellID() >> 20) & 1          # SiTarget plane bit: 0 = X, 1 = Y


FOLD = os.environ.get("FOLD", "")


def parts(tj, cid, fold):
    """The particles present in one cell: raw Geant4 indices, or folded (FOLD=k4)."""
    ks = tj.cell_truth(cid)
    return {fold(k) for k in ks} if fold else set(ks)


def owner(tj, hits, fold=None):
    """Dominant particle of `hits` if it is in >= 50 % of them, else None."""
    if not hits:
        return None
    c = collections.Counter(k for h in hits for k in parts(tj, h.getCellID(), fold))
    if not c:
        return None
    k, n = c.most_common(1)[0]
    return k if n >= 0.5 * len(hits) else None


def is_primary(p):
    if p.getCharge() == 0 or abs(p.getPDG()) == 15:
        return False
    if not (p.getGeneratorStatus() == 1
            or (len(p.getParents()) and abs(p.getParents()[0].getPDG()) == 15)):
        return False
    m = p.getMomentum()
    return math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2) >= PMIN


def main():
    path = sys.argv[1]
    maxev = int(sys.argv[2]) if len(sys.argv) > 2 else -1
    trk = collections.Counter()
    rows = []          # (own planes, correct, recoverable, one view)
    nev = 0
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == maxev:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        vv = [p for p in mcs if p.getGeneratorStatus() == 1][0].getVertex()
        if not (ZMIN <= vv.z <= ZMAX):
            continue
        nev += 1
        fold = None
        if FOLD == "k4":
            from truth_comparison import target_map
            fold = target_map(mcs)
        planes = collections.defaultdict(set)
        for h in f.get("SiTargetMeasurements"):
            for k in parts(tj, h.getCellID(), fold):
                planes[k].add(round(h.getPosition().z, 1))

        seen, both, xs, ys = set(), set(), set(), set()
        for cn in ("SiTargetTracks", "GlobalTracks"):
            for t in f.get(cn):
                hs = [h for h in t.getTrackerHits() if h.getType() == 0]
                if not hs:
                    continue
                key = frozenset(h.getObjectID().index for h in hs)
                if key in seen:
                    continue
                seen.add(key)
                ox = owner(tj, [h for h in hs if view_of(h) == 0], fold)
                oy = owner(tj, [h for h in hs if view_of(h) == 1], fold)
                if ox is not None and oy is not None:
                    trk["matched" if ox == oy else "mispaired"] += 1
                else:
                    trk["impure"] += 1
                if ox is not None:
                    xs.add(ox)
                if oy is not None:
                    ys.add(oy)
                if ox is not None and ox == oy:
                    both.add(ox)

        for k, p in enumerate(mcs):
            if not is_primary(p):
                continue
            correct = k in both
            recover = (not correct) and k in xs and k in ys
            one = (not correct) and ((k in xs) != (k in ys))
            rows.append((len(planes.get(k, ())), correct, recover, one))

    n = sum(trk.values())
    print(f"{path}\nSiTarget-vertex events: {nev}   written SiTarget tracks: {n}   "
          f"particles: {'folded (Table 1)' if FOLD == 'k4' else 'every Geant4 particle'}")
    for c in ("matched", "mispaired", "impure"):
        print(f"  tracks {c:9s} {trk[c]:6d}  {trk[c] / max(n, 1):.3f}")
    rows = np.array(rows, dtype=float)
    print(f"charged primaries + tau daughters, p > {PMIN} GeV: {len(rows)}")
    for lo, hi in BINS + [(0, 10 ** 6)]:
        s = (rows[:, 0] >= lo) & (rows[:, 0] < hi)
        lab = "all" if (lo, hi) == (0, 10 ** 6) else (f"{lo}-{hi}" if hi < 10 ** 6 else f">={lo}")
        if not s.any():
            continue
        cor, rec, one = rows[s, 1].mean(), rows[s, 2].mean(), rows[s, 3].mean()
        print(f"  own planes {lab:>6s}  n={int(s.sum()):5d}  correct {cor:.3f}  recoverable {rec:.3f}"
              f"  (oracle >= {cor + rec:.3f}, +{(rec / cor if cor else float('nan')):.0%})  one view {one:.3f}")


if __name__ == "__main__":
    main()
