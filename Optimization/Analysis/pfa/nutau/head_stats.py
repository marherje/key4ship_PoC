"""Where the head of a SiTarget track comes from (diagnostic for the vertex).

For SiTarget tracks with >= 20 hits that are >= 50 % one charged primary / tau daughter, of
SiTarget-vertex events: each of the first 3 hits per view is the particle's own, upstream of
its production vertex, another primary, a secondary e+-, another secondary, or noise; whether
the track starts on the particle's first own plane; and, for every foreign head hit, whether
the particle's own hit in that plane existed, was free or on a track, and how far it was.

    head_stats.py <tracks_seq.edm4hep.root> <MAXEV>
"""
import collections
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from podio.root_io import Reader
from pfa_truth import TruthJoin
maxev = int(sys.argv[2])
cnt = collections.Counter(); ntrk = 0; skipped = collections.Counter(); own_first = collections.Counter()
for iev, f in enumerate(Reader(sys.argv[1]).get("events")):
    if iev == maxev: break
    tj = TruthJoin(f); mcs = tj.mcs
    prim = [p for p in mcs if p.getGeneratorStatus() == 1]
    if not prim or not (0 <= prim[0].getVertex().z <= 1320): continue
    meas = list(f.get("SiTargetMeasurements"))
    ownz = collections.defaultdict(lambda: {0: [], 1: []})
    for h in meas:
        for k in tj.cell_truth(h.getCellID()):
            ownz[k][(h.getCellID() >> 20) & 1].append(h.getPosition().z)
    trks = list(f.get("SiTargetTracks"))
    onTrk = collections.Counter(h.getObjectID().index for t in trks for h in t.getTrackerHits() if h.getType() == 0)
    for t in trks:
        hs = [h for h in t.getTrackerHits() if h.getType() == 0]
        if len(hs) < 20: continue
        c = collections.Counter(k for h in hs for k in tj.cell_truth(h.getCellID()))
        k, m = c.most_common(1)[0]
        p = mcs[k]
        istau = len(p.getParents()) and abs(p.getParents()[0].getPDG()) == 15
        if m < 0.5 * len(hs) or p.getCharge() == 0 or not (p.getGeneratorStatus() == 1 or istau): continue
        vz = p.getVertex().z
        ntrk += 1
        for vw in (0, 1):
            hv = sorted((h for h in hs if ((h.getCellID() >> 20) & 1) == vw), key=lambda h: h.getPosition().z)
            oz = sorted(ownz[k][vw])
            # does the track start at the particle's first own plane in this view?
            if oz and hv:
                dz = hv[0].getPosition().z - oz[0]
                own_first['same' if abs(dz) < 1 else ('earlier' if dz < 0 else 'later')] += 1
            for i, h in enumerate(hv[:3]):
                z = h.getPosition().z
                d = tj.cell_truth(h.getCellID())
                if k in d: tag = 'own'
                elif z < vz - 1: tag = 'upstream'
                elif not d: tag = 'noise'
                else:
                    o = mcs[max(d, key=d.get)]
                    if o.getGeneratorStatus() == 1 or (len(o.getParents()) and abs(o.getParents()[0].getPDG()) == 15): tag = 'other primary'
                    elif abs(o.getPDG()) == 11: tag = 'secondary e'
                    else: tag = 'secondary other'
                cnt[(i, tag)] += 1
                # own hit present in the same plane?
                if tag != 'own':
                    oh = [g for g in meas if abs(g.getPosition().z - z) < 1 and k in tj.cell_truth(g.getCellID())]
                    if not oh:
                        skipped['no own hit in that plane'] += 1
                    else:
                        g = oh[0]; ax = 'xy'[vw]
                        du = abs(getattr(g.getPosition(), ax) - getattr(h.getPosition(), ax))
                        used = onTrk[g.getObjectID().index] > 0
                        skipped[('own used' if used else 'own free') + (' <0.1mm' if du < 0.1 else (' <0.5mm' if du < 0.5 else ' >0.5mm'))] += 1
print(sys.argv[1], "tracks", ntrk)
for i in range(3):
    tot = sum(v for (j, _), v in cnt.items() if j == i)
    print(f" head hit {i}: " + "  ".join(f"{tg} {cnt[(i, tg)] / tot:.2f}" for tg in ('own', 'upstream', 'other primary', 'secondary e', 'secondary other', 'noise')))
print(" track's first plane vs particle's first own plane:", dict(own_first))
print(" non-own head hits:", dict(skipped))
