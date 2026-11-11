"""Are the foreign hits on SiTarget tracks shared strips or another particle's own hits?

Companion of pairing_oracle.py. A strip is SHARED when two or more MC particles
(Geant4 secondaries folded onto their visible primary by TruthJoin) deposited in it.
For every written SiTarget track (SiTargetTracks + GlobalTracks, deduplicated by hit
set) and each strip view separately, the view's dominant particle is the one in most
of its hits, and each hit is classed as
  dominant only         only that particle crossed the strip;
  shared with dominant  it and at least one other particle did;
  other particle only   the dominant particle did not cross that strip at all;
  no truth              no MC deposit (noise).
Splitting shared strips can only fix the second class; the third is a hit taken from
a neighbouring particle by the per-view following (pattern recognition).
Reported for all views, and split by how much of the view the dominant owns.

    shared_hits.py <tracks_seq.edm4hep.root> [MAXEV]   env: ZMIN/ZMAX (SiTarget, mm)
    FOLD=k4: particles as in Table 1 (truth_comparison.target_map); default every Geant4 particle.
"""
import collections
import os
import sys

from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from pfa_truth import TruthJoin  # noqa: E402

ZMIN, ZMAX = float(os.environ.get("ZMIN", "0")), float(os.environ.get("ZMAX", "1320"))
FOLD = os.environ.get("FOLD", "")
CLASSES = ("dominant only", "shared with dominant", "other particle only", "no truth")
PURITY = [(0.0, 0.5, "view purity < 0.5"), (0.5, 0.8, "0.5 - 0.8"), (0.8, 1.01, ">= 0.8")]


def main():
    path = sys.argv[1]
    maxev = int(sys.argv[2]) if len(sys.argv) > 2 else -1
    per_hit = collections.Counter()
    by_pur = {lab: collections.Counter() for *_, lab in PURITY}
    nviews = collections.Counter()
    nev = 0
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == maxev:
            break
        tj = TruthJoin(f)
        if tj.mcs is None or len(tj.mcs) == 0:
            continue
        vz = [p for p in tj.mcs if p.getGeneratorStatus() == 1][0].getVertex().z
        if not (ZMIN <= vz <= ZMAX):
            continue
        nev += 1
        if FOLD == "k4":
            from truth_comparison import target_map
            fold = target_map(tj.mcs)
            cset = lambda cid: {fold(k) for k in tj.cell_truth(cid)}  # noqa: E731
        else:
            cset = lambda cid: set(tj.cell_truth(cid))  # noqa: E731
        for h in f.get("SiTargetMeasurements"):
            per_hit[min(len(cset(h.getCellID())), 3)] += 1
        seen = set()
        for cn in ("SiTargetTracks", "GlobalTracks"):
            for t in f.get(cn):
                hs = [h for h in t.getTrackerHits() if h.getType() == 0]
                key = frozenset(h.getObjectID().index for h in hs)
                if not hs or key in seen:
                    continue
                seen.add(key)
                for vw in (0, 1):
                    own = [cset(h.getCellID()) for h in hs
                           if ((h.getCellID() >> 20) & 1) == vw]
                    c = collections.Counter(k for s in own for k in s)
                    if not c:
                        continue
                    dom, ndom = c.most_common(1)[0]
                    pur = ndom / len(own)
                    lab = next(lb for lo, hi, lb in PURITY if lo <= pur < hi)
                    nviews[lab] += 1
                    for s in own:
                        if not s:
                            cls = "no truth"
                        elif dom in s:
                            cls = "dominant only" if len(s) == 1 else "shared with dominant"
                        else:
                            cls = "other particle only"
                        by_pur[lab][cls] += 1

    n = sum(per_hit.values())
    print(f"{path}\nSiTarget-vertex events {nev}; SiTarget measurements {n}; particles: "
          f"{'folded (Table 1)' if FOLD == 'k4' else 'every Geant4 particle'}")
    for k in sorted(per_hit):
        print(f"  strips with {k if k < 3 else '>=3'} particle(s): {per_hit[k] / n:.3f}")
    tot = collections.Counter()
    for cnt in by_pur.values():
        tot.update(cnt)
    rows = [("all views", sum(nviews.values()), tot)] + [(lb, nviews[lb], by_pur[lb]) for *_, lb in PURITY]
    print("hits on written tracks, per view, against the view's dominant particle:")
    print(f"  {'':18s} {'views':>6s} {'hits':>7s}  " + "  ".join(f"{c:>20s}" for c in CLASSES))
    for lab, nv, cnt in rows:
        m = sum(cnt.values())
        print(f"  {lab:18s} {nv:6d} {m:7d}  " + "  ".join(f"{cnt[c] / max(m, 1):20.3f}" for c in CLASSES))


if __name__ == "__main__":
    main()
