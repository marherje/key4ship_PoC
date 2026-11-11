"""chi2/ndf of pure primary-muon segments per detector vs true momentum."""
import sys, math, collections
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
def q(v,f):
    v=sorted(v); return v[int(f*(len(v)-1))] if v else float('nan')
ev=Reader(sys.argv[1]).get("events")
nmax=int(sys.argv[2]) if len(sys.argv)>2 else len(ev)
bins=[0,2,5,10,20,50,1e9]
R=collections.defaultdict(list)
for i in range(min(nmax,len(ev))):
    f=ev[i]; tj=TruthJoin(f); mu=tj.primary_muon()
    if mu is None: continue
    mi=tj.index_of(mu); m=mu.getMomentum(); p0=math.sqrt(m.x**2+m.y**2+m.z**2)
    b=max(k for k in range(len(bins)-1) if p0>=bins[k])
    for k,coll in enumerate(("SiTargetTracks","SiPadTracks","MTCTracks")):
        for t in f.get(coll):
            idx,pur,_=tj.track_truth(t)
            if idx!=mi or pur<0.999: continue
            ndf=t.getNdf()
            if ndf<=0: continue
            R[(k,b)].append((t.getChi2(), ndf, t.trackerHits_size()))
print("det  p-bin       N  med ndf  med chi2/ndf  p90 chi2/ndf  med chi2/(ndf-5)")
for (k,b) in sorted(R):
    v=R[(k,b)]
    print(f"{['SiT','SiP','MTC'][k]:4s} {bins[b]:>4g}-{bins[b+1]:<6g} {len(v):5d} {q([x[1] for x in v],.5):7.0f} "
          f"{q([x[0]/x[1] for x in v],.5):12.2f} {q([x[0]/x[1] for x in v],.9):12.2f} {q([x[0]/max(x[1]-5,1) for x in v],.5):14.2f}")
