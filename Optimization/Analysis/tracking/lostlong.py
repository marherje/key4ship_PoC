"""Long primary muons (>=8 MTC planes) with no segment dominated by them: where did their hits go."""
import sys, math, collections, pickle
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
ev=Reader(sys.argv[1]).get("events")
rows=[]
for i in range(len(ev)):
    f=ev[i]; tj=TruthJoin(f); mu=tj.primary_muon()
    if mu is None: continue
    mi=tj.index_of(mu)
    muh=[]; nall=0
    for h in f.get("MTCSciFiMeasurements"):
        nall+=1
        d=tj.cell_truth(h.getCellID())
        if d and max(d,key=d.get)==mi: muh.append(h)
    planes=sorted(set(round(h.getPosition().z) for h in muh))
    if len(planes)<8: continue
    trks=[(c,t) for c in ("GlobalTracks","SiTargetTracks","SiPadTracks","MTCTracks") for t in f.get(c)]
    if any(tj.track_truth(t)[0]==mi for c,t in trks): continue
    mucells=set(h.getCellID() for h in muh)
    used=collections.Counter(); owner=collections.Counter()
    for c,t in trks:
        n=sum(1 for h in t.getTrackerHits() if h.getCellID() in mucells)
        if n: used[c]+=n; idx,pur,_=tj.track_truth(t); owner[(f.get("MCParticles")[idx].getPDG() if idx is not None else 0)]+=n
    m=mu.getMomentum(); p0=math.sqrt(m.x**2+m.y**2+m.z**2)
    # hits per plane of the muon, and of everything, in the muon's first planes
    perplane=collections.Counter(round(h.getPosition().z) for h in muh)
    rows.append(dict(ev=i,p0=p0,planes=len(planes),z0=planes[0],z1=planes[-1],nMuHits=len(muh),nMTC=nall,
                     usedBy=dict(used),owner=dict(owner),muHitsPerPlane=len(muh)/len(planes),
                     tx=m.x/m.z, ty=m.y/m.z, zv=mu.getVertex().z))
pickle.dump(rows,open(sys.argv[2],"wb"))
for r in rows:
    print(f"ev {r['ev']:4d} p {r['p0']:6.1f} planes {r['planes']:3d} z {r['z0']:6d}->{r['z1']:6d} zv {r['zv']:7.0f} "
          f"muHits {r['nMuHits']:3d} ({r['muHitsPerPlane']:.1f}/pl) MTChits {r['nMTC']:5d} tx {r['tx']:+.2f} ty {r['ty']:+.2f} used {r['usedBy']} owners {r['owner']}")
