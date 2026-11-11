"""numu CC primary muons crossing <=3 MTC planes: what we reconstruct of them in the silicon,
and what E_nu would gain if their momentum were known (oracle and smeared)."""
import sys, math, random, collections
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'pfa'))
from podio.root_io import Reader
from pfa_truth import TruthJoin
from enu_perf import median, sigma68, summary_names
random.seed(1)
rd = Reader(sys.argv[1]); names = summary_names(rd); ev = rd.get("events")
rows = []; allcc = []
for i in range(len(ev)):
    f = ev[i]; tj = TruthJoin(f); mu = tj.primary_muon(); nu = tj.neutrino()
    sm = f.get("PFASummary")
    if mu is None or nu is None or len(sm) == 0: continue
    s = dict(zip(names, list(sm[0].getParameters())))
    mi = tj.index_of(mu); m = mu.getMomentum(); p = math.sqrt(m.x**2 + m.y**2 + m.z**2)
    th = math.atan2(math.hypot(m.x, m.y), m.z); Emu = math.sqrt(p * p + 0.10566**2)
    def nmu(coll, key):
        zs = set(); n = 0
        for h in f.get(coll):
            d = tj.cell_truth(h.getCellID())
            if d and max(d, key=d.get) == mi: n += 1; zs.add(round(h.getPosition().z))
        return n, len(zs)
    _, mtcPl = nmu("MTCSciFiMeasurements", 0)
    rec = dict(ev=i, p=p, th=th, Emu=Emu, enu=nu.getEnergy(), mtcPl=mtcPl, ehad=s["pfa_E_had"], pfa=s["pfa_E_nu"], found=s["pfa_p_mu"] > 0)
    allcc.append(rec)
    if mtcPl > 3: continue
    nst, stPl = nmu("SiTargetMeasurements", 0); nsp, spPl = nmu("SiPadMeasurements", 1)
    best = None; longest = 0; mulen = 0
    for coll in ("GlobalTracks", "SiTargetTracks", "SiPadTracks", "MTCTracks"):
        for t in f.get(coll):
            hs = list(t.getTrackerHits()); zs = [h.getPosition().z for h in hs]
            span = (max(zs) - min(zs)) if zs else 0
            longest = max(longest, span)
            idx, pur, _ = tj.track_truth(t)
            if idx == mi and span > mulen: mulen = span; best = (coll, t.getType(), len(hs), pur)
    rec.update(stPl=stPl, spPl=spPl, trk=best, mulen=mulen, isLongest=(best is not None and mulen >= longest - 1e-6))
    rows.append(rec)
print(f"numu CC with a primary muon: {len(allcc)};  muon crossing <=3 MTC planes: {len(rows)}")
print("  p_true median %.1f GeV (p16 %.1f, p84 %.1f);  theta median %.0f mrad" % (median([r['p'] for r in rows]), sorted(r['p'] for r in rows)[int(.16*len(rows))], sorted(r['p'] for r in rows)[int(.84*len(rows))], 1e3*median([r['th'] for r in rows])))
print("  SiTarget planes crossed: median %d; >=10 planes: %d;  SiPad planes: median %d" % (median([r['stPl'] for r in rows]), sum(r['stPl'] >= 10 for r in rows), median([r['spPl'] for r in rows])))
c = collections.Counter((r['trk'][0] if r['trk'] else 'none') for r in rows); print("  reconstructed track dominated by the muon (longest of them):", dict(c))
print("  of those with a track: muon track is the longest track in the event: %d / %d" % (sum(r['isLongest'] for r in rows if r['trk']), sum(1 for r in rows if r['trk'])))
print("  PFA found a muon anyway: %d" % sum(r['found'] for r in rows))
def scen(label, recover):
    ratio = []
    for r in allcc:
        e = r['pfa']
        if r in rows and r['trk'] and not r['found']:
            pm = recover(r)
            if pm is not None: e = r['ehad'] + math.sqrt(pm * pm + 0.10566**2)
        ratio.append(e / r['enu'])
    sub = [ (r['ehad'] + math.sqrt(recover(r)**2+0.011) if (r['trk'] and not r['found'] and recover(r) is not None) else r['pfa']) / r['enu'] for r in rows]
    print(f"  {label:44s} all numu CC: median {median(ratio):.3f} sigma68 {sigma68(ratio):.3f} | these events: median {median(sub):.3f} sigma68 {sigma68(sub):.3f}")
print("E_nu scenarios (muons with a silicon track and no PFA muon):")
scen("now (no muon)", lambda r: None)
scen("p known exactly (oracle)", lambda r: r['p'])
scen("p smeared 25 % (MCS-like)", lambda r: r['p'] * max(0.05, random.gauss(1, 0.25)))
scen("p smeared 50 %", lambda r: r['p'] * max(0.05, random.gauss(1, 0.5)))
