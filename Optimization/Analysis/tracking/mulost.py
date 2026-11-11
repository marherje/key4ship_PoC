"""numu CC primary muons: which have a GlobalTrack dominated by them, vs truth-hit content."""
import sys, math, collections
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
ev=Reader(sys.argv[1]).get("events")
T=collections.defaultdict(lambda:[0,0])
P=collections.defaultdict(lambda:[0,0])
A=collections.defaultdict(lambda:[0,0])
lostSeg=collections.Counter()
for i in range(len(ev)):
    f=ev[i]; tj=TruthJoin(f); mu=tj.primary_muon()
    if mu is None: continue
    mi=tj.index_of(mu); m=mu.getMomentum(); p0=math.sqrt(m.x**2+m.y**2+m.z**2)
    th=math.atan2(math.hypot(m.x,m.y),m.z)
    planes=set()
    for h in f.get("MTCSciFiMeasurements"):
        d=tj.cell_truth(h.getCellID())
        if d and max(d,key=d.get)==mi: planes.add(round(h.getPosition().z))
    np_=len(planes)
    has=any(tj.track_truth(t)[0]==mi for t in f.get("GlobalTracks"))
    seg=any(tj.track_truth(t)[0]==mi for c in ("SiTargetTracks","SiPadTracks","MTCTracks") for t in f.get(c))
    kb=('0' if np_==0 else '1-3' if np_<4 else '4-7' if np_<8 else '8-15' if np_<16 else '16+')
    T[kb][has]+=1
    pb=('<1' if p0<1 else '1-3' if p0<3 else '3-10' if p0<10 else '10+')
    if np_>=8: P[pb][has]+=1
    ab=('<0.1' if th<0.1 else '0.1-0.3' if th<0.3 else '0.3-0.6' if th<0.6 else '>0.6')
    if np_>=8: A[ab][has]+=1
    if np_>=8 and not has: lostSeg[seg]+=1
for name,D_ in (("muon MTC planes (truth)",T),("p0, if >=8 planes",P),("theta [rad], if >=8 planes",A)):
    print(name)
    for k in sorted(D_): n0,n1=D_[k]; print(f"   {k:8s} N={n0+n1:4d}  with GT {n1/(n0+n1):.2f}  lost {n0}")
print("lost with >=8 planes: has a local segment dominated by mu:", dict(lostSeg))
