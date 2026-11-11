"""Why are high-p GENIE muon tracks MTC-only, and what is wrong with their p."""
import sys, math, collections, pickle
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
def q(v,f):
    v=sorted(v); return v[int(f*(len(v)-1))] if v else float('nan')
ev=Reader(sys.argv[1]).get("events")
rows=[]
for i in range(len(ev)):
    f=ev[i]; tj=TruthJoin(f); mu=tj.primary_muon()
    if mu is None: continue
    mi=tj.index_of(mu); m=mu.getMomentum(); p0=math.sqrt(m.x**2+m.y**2+m.z**2)
    # truth muon hits per detector (measurements)
    nh={}
    zmtc=[]
    for k,coll in enumerate(("SiTargetMeasurements","SiPadMeasurements","MTCSciFiMeasurements")):
        n=0
        for h in f.get(coll):
            d=tj.cell_truth(h.getCellID())
            if d and max(d,key=d.get)==mi: n+=1
            if k==2: zmtc.append(h.getPosition().z)
        nh[k]=n
    zmtc0=min(zmtc) if zmtc else 1e9
    # local segments of the muon
    seg={}
    for k,coll in enumerate(("SiTargetTracks","SiPadTracks","MTCTracks")):
        seg[k]=sum(1 for t in f.get(coll) if tj.track_truth(t)[0]==mi)
    for coll in ("GlobalTracks","MTCTracks"):
        for t in f.get(coll):
            if not (t.getType()&4): continue
            idx,pur,_=tj.track_truth(t)
            if idx!=mi: continue
            st={s.location:s for s in t.getTrackStates() if s.location in (2,3)}
            if 2 not in st or 3 not in st or st[2].omega==0: continue
            nmh=t.trackerHits_size()
            rows.append(dict(coll=coll,type=t.getType(),p0=p0,pf=1/abs(st[2].omega),pl=1/abs(st[3].omega),
                 zf=st[2].referencePoint.z, zl=st[3].referencePoint.z, zv=mu.getVertex().z, zmtc0=zmtc0,
                 nst=nh[0],nsp=nh[1],nmtc=nh[2],segst=seg[0],segsp=seg[1],nhits=nmh,pur=pur,
                 chi2ndf=t.getChi2()/max(t.getNdf(),1), sig=math.sqrt(max(st[2].getCovMatrix(4,4) if False else 0,0)),
                 qok=(st[2].omega<0)==(mu.getCharge()<0), ev=i))
pickle.dump(rows,open(sys.argv[2],"wb"))
print("rows",len(rows))
