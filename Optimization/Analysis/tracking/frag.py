"""MTC muon coverage: how many segments, which z range each covers vs the muon's hits."""
import sys, math, pickle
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
    muz=[]; allmtc=0
    for h in f.get("MTCSciFiMeasurements"):
        d=tj.cell_truth(h.getCellID())
        if d and max(d,key=d.get)==mi: muz.append(round(h.getPosition().z,1))
    if len(muz)<10: continue
    segs=[]
    for coll in ("GlobalTracks","MTCTracks"):
        for t in f.get(coll):
            if not (t.getType()&4): continue
            # muon hits in this track, z range of its MTC hits
            zs=[]; nmu=0; n=0
            for h in t.getTrackerHits():
                z=h.getPosition().z
                if z<min(muz)-50: continue
                n+=1
                d=tj.cell_truth(h.getCellID())
                if d and max(d,key=d.get)==mi: nmu+=1; zs.append(z)
            if nmu>=3: segs.append((coll,t.getType(),n,nmu,min(zs),max(zs)))
    out.append(dict(ev=i,p0=p0,zv=mu.getVertex().z,nmu=len(muz),zmin=min(muz),zmax=max(muz),segs=segs))
pickle.dump(out,open(sys.argv[2],"wb"))
