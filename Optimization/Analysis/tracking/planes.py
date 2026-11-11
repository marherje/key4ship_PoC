import sys, math, pickle, collections
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
ev=Reader(sys.argv[1]).get("events")
out=[]
for i in range(len(ev)):
    f=ev[i]; tj=TruthJoin(f); mu=tj.primary_muon()
    if mu is None: continue
    mi=tj.index_of(mu); m=mu.getMomentum(); p0=math.sqrt(m.x**2+m.y**2+m.z**2)
    if p0<5: continue
    muP=collections.Counter()
    for h in f.get("MTCSciFiMeasurements"):
        d=tj.cell_truth(h.getCellID())
        if d and max(d,key=d.get)==mi: muP[round(h.getPosition().z,0)]+=1
    if len(muP)<6: continue
    for coll in ("GlobalTracks","MTCTracks"):
        for t in f.get(coll):
            if t.getType()!=4: continue
            tp=set(); nmu=0
            for h in t.getTrackerHits():
                d=tj.cell_truth(h.getCellID())
                if d and max(d,key=d.get)==mi: nmu+=1; tp.add(round(h.getPosition().z,0))
            if nmu<3: continue
            st={s.location:s for s in t.getTrackStates() if s.location in (2,3)}
            pf=1/abs(st[2].omega) if 2 in st and st[2].omega else float('nan')
            zs=sorted(muP)
            inside=[z for z in zs if min(tp)-1<=z<=max(tp)+1]
            out.append(dict(ev=i,p0=p0,pf=pf,muPlanes=len(zs),trkPlanes=len(tp),inRange=len(inside),
                 before=sum(1 for z in zs if z<min(tp)-1), after=sum(1 for z in zs if z>max(tp)+1),
                 hitsPerPlane=sum(muP.values())/len(muP), zmu0=zs[0], ztrk0=min(tp), zv=mu.getVertex().z))
pickle.dump(out,open(sys.argv[2],"wb"))
