"""CLUE3D vs cone linking (and the layer sum) on the same events.

Usage: cone_compare.py out.json label1=pfa1.root [label2=pfa2.root ...]

Per file:
  * 3D clusters per event, energy left unclustered (outliers);
  * purity: energy-weighted fraction of a 3D cluster's hit energy from its
    dominant MC particle (merging);
  * completeness: energy-weighted fraction of a primary's clustered hit energy
    that lands in its best 3D cluster (splitting);
  * pointing: fraction of 3D-cluster energy whose axis passes within 30 / 100 /
    300 mm of the PFA vertex;
  * E_had / E_had,true (NC) and E_nu / E_nu,true (numu CC, nue CC).
"""
import sys, json, math
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent))
from podio.root_io import Reader
from pfa_truth import TruthJoin
from enu_perf import median, sigma68, summary_names, CLUSTER_COLLS, LEPTONS, NU_PDGS

out = sys.argv[1]
files = [a.split("=", 1) for a in sys.argv[2:]]
MAXEV = 2000
res = {}
for label, path in files:
    r = Reader(path)
    names = summary_names(r)
    ev = r.get("events")
    rows = []
    for i in range(min(len(ev), MAXEV)):
        f = ev[i]
        sm = f.get("PFASummary")
        if len(sm) == 0:
            continue
        s = dict(zip(names, list(sm[0].getParameters())))
        tj = TruthJoin(f)
        nu = tj.neutrino()
        if nu is None:
            continue
        lep = tj.primary_lepton()
        klass = "NC" if lep is None else {13: "numu CC", 11: "nue CC"}.get(abs(lep.getPDG()), "nutau CC")
        ehad_true = 0.0
        for p in tj.mcs:
            if p.getGeneratorStatus() != 1:
                continue
            if abs(p.getPDG()) in LEPTONS or abs(p.getPDG()) in NU_PDGS:
                continue
            ehad_true += max(0.0, p.getEnergy() - p.getMass())
        muidx = tj.index_of(tj.primary_muon())

        # truth of every layer cluster, by object identity of its hits
        def clu_truth(cl):
            acc = {}
            for h in cl.getHits():
                for idx, e in tj.cell_truth(h.getCellID()).items():
                    acc[idx] = acc.get(idx, 0.0) + e
            return acc

        tot_by_mc = {}          # all layer clusters
        for coll in CLUSTER_COLLS:
            for cl in f.get(coll):
                for idx, e in clu_truth(cl).items():
                    tot_by_mc[idx] = tot_by_mc.get(idx, 0.0) + e
        had = f.get("HadronicClusters")
        vok = s["pfa_vtx_source"] > 0
        vx, vy, vz = s["pfa_vtx_x"], s["pfa_vtx_y"], s["pfa_vtx_z"]
        n3d = 0
        e3d = 0.0
        pur_num = pur_den = 0.0
        best_in = {}            # mc idx -> largest share in one 3D cluster
        point = [0.0, 0.0, 0.0]
        point_den = 0.0
        for hc in had:
            n3d += 1
            e = hc.getEnergy()
            e3d += e
            acc = {}
            for cl in hc.getClusters():
                for idx, x in clu_truth(cl).items():
                    acc[idx] = acc.get(idx, 0.0) + x
            t = sum(acc.values())
            if t > 0:
                pur_num += e * max(acc.values()) / t
                pur_den += e
            for idx, x in acc.items():
                best_in[idx] = max(best_in.get(idx, 0.0), x)
            sp = list(hc.getShapeParameters())
            if vok and len(sp) > 6:
                p = hc.getPosition()
                rx, ry, rz = vx - p.x, vy - p.y, vz - p.z
                tt = rx * sp[4] + ry * sp[5] + rz * sp[6]
                d = math.sqrt(max(0.0, rx * rx + ry * ry + rz * rz - tt * tt))
                for k, cut in enumerate((30.0, 100.0, 300.0)):
                    if d < cut:
                        point[k] += e
                point_den += e
        # completeness over non-muon particles
        comp_num = comp_den = 0.0
        for idx, tot in tot_by_mc.items():
            if idx == muidx or tot <= 0:
                continue
            comp_num += best_in.get(idx, 0.0)
            comp_den += tot
        rows.append(dict(klass=klass, enu=nu.getEnergy(), ehad=ehad_true,
                         E_nu=s["pfa_E_nu"], E_had=s["pfa_E_had"],
                         E_had_layers=s["pfa_E_had_layers"],
                         E_uncl=s["pfa_E_had_unclustered"], n3d=n3d, e3d=e3d,
                         pur_num=pur_num, pur_den=pur_den,
                         comp_num=comp_num, comp_den=comp_den,
                         point=point, point_den=point_den, mu=s["pfa_p_mu"] > 0))
        del f
    res[label] = rows
    print(f"{label}: {len(rows)} events", flush=True)
json.dump(res, open(out, "w"))


def report(res):
    for label, rows in res.items():
        print(f"\n=== {label}")
        n = len(rows)
        print(f"  3D clusters/event mean {sum(r['n3d'] for r in rows)/n:.1f}  median {median([r['n3d'] for r in rows]):.0f}")
        eu = sum(r["E_uncl"] for r in rows)
        e3 = sum(r["e3d"] for r in rows)
        print(f"  unclustered E (calibrated) / 3D E (raw) summed: {eu:.1f} / {e3:.1f} GeV")
        pn = sum(r["pur_num"] for r in rows); pd = sum(r["pur_den"] for r in rows)
        cn = sum(r["comp_num"] for r in rows); cd = sum(r["comp_den"] for r in rows)
        print(f"  purity (E-weighted) {pn/pd:.3f}   completeness (non-muon, E-weighted) {cn/cd:.3f}")
        pd2 = sum(r["point_den"] for r in rows)
        print("  axis within 30/100/300 mm of vertex: " +
              " / ".join(f"{sum(r['point'][k] for r in rows)/pd2:.3f}" for k in range(3)))
        for kl, key, truth in [("NC", "E_had", "ehad"), ("numu CC", "E_nu", "enu"), ("nue CC", "E_nu", "enu")]:
            sel = [r[key] / r[truth] for r in rows if r["klass"] == kl and r[truth] > 0]
            print(f"  {kl:8s} {key}/true median {median(sel):.3f} sigma68 {sigma68(sel):.3f}  (N={len(sel)})")
        sel = [r["E_nu"] / r["enu"] for r in rows if r["klass"] == "numu CC" and r["mu"]]
        print(f"  numu CC, muon found, E_nu/true median {median(sel):.3f} sigma68 {sigma68(sel):.3f}")


report(res)
