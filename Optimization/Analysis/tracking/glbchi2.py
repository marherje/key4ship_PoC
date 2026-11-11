"""chi2/ndf of GlobalTracks vs true momentum, by detector combination (type bits) and purity."""
import sys, math, collections
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
def q(v,f):
    v=sorted(v); return v[int(f*(len(v)-1))] if v else float('nan')
ev=Reader(sys.argv[1]).get("events")
bins=[0,2,5,10,20,50,1e9]
R=collections.defaultdict(list)
for i in range(len(ev)):
    f=ev[i]; tj=TruthJoin(f)
    for t in f.get("GlobalTracks"):
        idx,pur,_=tj.track_truth(t)
        if idx is None or t.getNdf()<=0: continue
        p=tj.particles[idx] if hasattr(tj,'particles') else None
        mc=f.get("MCParticles")[idx]
        m=mc.getMomentum(); p0=math.sqrt(m.x**2+m.y**2+m.z**2)
        b=max(k for k in range(len(bins)-1) if p0>=bins[k])
        cls='mu' if abs(mc.getPDG())==13 else 'had'
        pc='pure' if pur>=0.999 else 'mixed'
        R[(t.getType(),cls,pc,b)].append(t.getChi2()/t.getNdf())
print("type cls pur   p-bin       N  med chi2/ndf  p90")
for key in sorted(R):
    v=R[key]
    if len(v)<5: continue
    ty,cls,pc,b=key
    print(f"{ty:4d} {cls:3s} {pc:5s} {bins[b]:>4g}-{bins[b+1]:<6g} {len(v):5d} {q(v,.5):12.2f} {q(v,.9):6.2f}")
