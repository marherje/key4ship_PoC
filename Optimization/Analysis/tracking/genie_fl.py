import sys, math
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
    for coll in ("GlobalTracks","MTCTracks"):
        for t in f.get(coll):
            if not (t.getType()&4): continue
            if tj.track_truth(t)[0]!=mi: continue
            st={s.location:s for s in t.getTrackStates() if s.location in (2,3)}
            if 2 not in st or 3 not in st or st[2].omega==0 or st[3].omega==0: continue
            rows.append((t.getType(), p0, 1/abs(st[2].omega), 1/abs(st[3].omega), st[2].referencePoint.z, mu.getVertex().z))
for lab,sel in (("MTC-only (type 4)",lambda r:r[0]==4),("spliced (type 6/7)",lambda r:r[0]!=4)):
    for lo,hi in ((2,5),(5,10),(10,20),(20,1e9)):
        rr=[r for r in rows if sel(r) and lo<=r[1]<hi]
        if not rr: continue
        print(f"{lab:20s} p {lo:>2}-{hi if hi<1e8 else 'inf':>3}: N {len(rr):3d}  p_first/p0-1 {q([r[2]/r[1]-1 for r in rr],.5):+.3f}  p_last/p0-1 {q([r[3]/r[1]-1 for r in rr],.5):+.3f}  (p_first-p_last) {q([r[2]-r[3] for r in rr],.5):+.2f} GeV  z_first-z_vtx {q([r[4]-r[5] for r in rr],.5):.0f} mm")
