"""E_nu / E_had with and without the PFA, and with CLUE3D, on the same events.

A  cal      : calorimetry only -- every layer cluster, e/h applied, no muon handling
A2 cal+mu   : A + E_mu from the tracker's muon (if the PFA found one), deposit NOT subtracted
B  pfa      : pfa_E_nu of the default PFA (layer-cluster sum, muon subtracted along its path)
C  pfa-clue : pfa_E_nu of the PFA with E_had from the CLUE3D clusters
Usage: enu_compare.py default_pfa.root clue_pfa.root out.json
"""
import sys, os, math, json
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
from podio.root_io import Reader
from pfa_truth import TruthJoin
from enu_perf import median, sigma68, summary_names, CLUSTER_COLLS, EOVERH_ECAL, EOVERH_MTC, LEPTONS, NU_PDGS
MMU = 0.10566
ra, rc = Reader(sys.argv[1]), Reader(sys.argv[2])
na, nc = summary_names(ra), summary_names(rc)
ea, ec = ra.get("events"), rc.get("events")
rows = []
for i in range(len(ea)):
    fa, fc = ea[i], ec[i]
    sa = fa.get("PFASummary"); sc = fc.get("PFASummary")
    if len(sa) == 0 or len(sc) == 0: continue
    s = dict(zip(na, list(sa[0].getParameters()))); t = dict(zip(nc, list(sc[0].getParameters())))
    tj = TruthJoin(fa); nu = tj.neutrino(); lep = tj.primary_lepton()
    if nu is None: continue
    klass = "NC" if lep is None else {13: "numu CC", 11: "nue CC"}.get(abs(lep.getPDG()), "nutau CC")
    ehad_true = 0.0; zv = None
    for p in tj.mcs:
        if p.getGeneratorStatus() != 1: continue
        if zv is None: zv = p.getVertex().z
        if abs(p.getPDG()) in LEPTONS or abs(p.getPDG()) in NU_PDGS: continue
        ehad_true += max(0.0, p.getEnergy() - p.getMass())
    cal = 0.0
    for coll in CLUSTER_COLLS:
        for cl in fa.get(coll):
            cal += (EOVERH_MTC if cl.getType() // 10 == 2 else EOVERH_ECAL) * cl.getEnergy()
    pmu = s["pfa_p_mu"]; emu = math.sqrt(pmu * pmu + MMU * MMU) if pmu > 0 else 0.0
    rows.append(dict(klass=klass, enu=nu.getEnergy(), ehad=ehad_true, zv=zv, mu=pmu > 0, src=s["pfa_p_mu_source"],
                     cal=cal, calmu=cal + emu, pfa=s["pfa_E_nu"], clue=t["pfa_E_nu"],
                     had_pfa=s["pfa_E_had"], had_clue=t["pfa_E_had"]))
    del fa, fc
json.dump(rows, open(sys.argv[3], "w"))
M = [("cal", "A no PFA: calorimetry"), ("calmu", "A2 calorimetry + tracker muon"), ("pfa", "B PFA, layer sum"), ("clue", "C PFA, CLUE3D")]
def tab(sel, title, truth="enu", methods=M):
    print(f"\n{title}  N={len(sel)}")
    for k, lab in methods:
        r = [x[k] / x[truth] for x in sel if x[truth] > 0]
        print(f"  {lab:32s} median {median(r):.3f}  bias {median(r)-1:+.3f}  sigma68 {sigma68(r):.3f}")
cc = [r for r in rows if r["klass"] == "numu CC"]
tab(cc, "numu CC E_nu")
tab([r for r in cc if r["mu"]], "numu CC E_nu, muon found")
tab([r for r in cc if not r["mu"]], "numu CC E_nu, no muon found")
tab([r for r in rows if r["klass"] == "nue CC"], "nue CC E_nu")
tab([r for r in rows if r["klass"] == "NC"], "NC E_had (vs true E_had)", "ehad",
    [("cal", "A no PFA: calorimetry"), ("had_pfa", "B PFA, layer sum"), ("had_clue", "C PFA, CLUE3D")])
print("\nnumu CC median E_nu ratio by E_nu,true bin")
for lo, hi in [(0, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 1e9)]:
    sel = [r for r in cc if lo <= r["enu"] < hi]
    print(f"  {lo}-{hi:g} N={len(sel):4d} " + "  ".join(f"{k} {median([x[k]/x['enu'] for x in sel]):.3f}/{sigma68([x[k]/x['enu'] for x in sel]):.3f}" for k, _ in M))
print("\nnumu CC median E_nu ratio by true vertex z bin")
for lo, hi in [(-2000, -500), (-500, 500), (500, 1500), (1500, 2500), (2500, 3400)]:
    sel = [r for r in cc if r["zv"] is not None and lo <= r["zv"] < hi]
    print(f"  {lo}..{hi} N={len(sel):4d} " + "  ".join(f"{k} {median([x[k]/x['enu'] for x in sel]):.3f}" for k, _ in M))
