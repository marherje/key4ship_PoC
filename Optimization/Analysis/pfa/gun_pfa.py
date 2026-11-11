import sys, math
from podio.root_io import Reader
def q(v,f):
    v=sorted(v); return v[int(f*(len(v)-1))] if v else float('nan')
for path in sys.argv[1:]:
    ev=Reader(path).get("events"); el, true_loss, pspec, pfin, src, iron = [],[],[],[],[],[]
    for i in range(len(ev)):
        f=ev[i]
        mu=next((m for m in f.get("MCParticles") if abs(m.getPDG())==13 and m.getGeneratorStatus()==1),None)
        pm=mu.getMomentum(); p0=math.sqrt(pm.x**2+pm.y**2+pm.z**2)
        a=mu.getMomentumAtEndpoint(); p1=math.sqrt(a.x**2+a.y**2+a.z**2)
        pids=f.get("MuonPID"); cands=f.get("MuonCandidates")
        if len(pids)==0: continue
        par=list(pids[0].getParameters())
        c=cands[0]; m=c.getMomentum(); p=math.sqrt(m.x**2+m.y**2+m.z**2)
        el.append(par[-1]); iron.append(par[6]); pspec.append(par[-2]/p0-1); pfin.append(p/p0-1); src.append(par[8])
        if p1>0: true_loss.append(p0-p1)
    print(f"{path.split('/')[-1]}: cands {len(el)}  corridor eLoss median {q(el,.5):.2f} GeV  iron {q(iron,.5):.0f} mm  "
          f"true p0-p_end median {q(true_loss,.5):.2f} GeV  | pSpec/p0-1 {q(pspec,.5):+.3f}  p_PFA/p0-1 {q(pfin,.5):+.3f}  by-range frac {sum(src)/len(src):.2f}")
