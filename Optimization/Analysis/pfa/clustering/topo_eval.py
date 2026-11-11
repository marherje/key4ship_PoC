"""Clustering performance on a standardized topology (launch_topo_sims.sh): splitting AND merging.

Reads the PFA output of one sample (pfa_seq.edm4hep.root: HadronicClusters, layer clusters, MC
truth) and, per event, attributes every hit's energy to a truth particle:
  * the generated primary it descends from (ddsim's default stores only primaries);
  * under a tau primary, the tau's direct daughter instead (T7 keeps every particle), so the
    tau's visible decay products are judged as the particles they are.
Then, with tot[p] the particle's energy in ALL layer clusters (clustered or not):
  * purity: energy-weighted fraction of a 3D cluster's energy from its dominant particle;
  * completeness: the particle's energy in its best 3D cluster over tot[p] (muons left out, as
    in cone_compare.py: the muon finder handles them);
  * separated (per particle): a visible non-muon particle (tot >= 2 % of the event's) is the
    dominant particle of its best cluster and holds > 50 % of its energy there (a pi0, two
    photon showers, only has to dominate); reported per particle type and as the fraction of
    particles separated, plus the all-particles event flag;
  * confusion: for each ordered pair of particle types (i, j), the share of i's energy inside
    j's best cluster;
  * electron direction: angle between the true e- and the axis of its best cluster [mrad];
  * T7: the tau decay channel (e, mu or hadronic) from its daughters.
Writes per-event arrays (for bootstrap intervals) and sums to the JSON.

Usage: topo_eval.py out.json pfa_seq.edm4hep.root
"""
import json, math, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from podio.root_io import Reader
from pfa_truth import TruthJoin
from enu_perf import CLUSTER_COLLS

NAME = {11: "e", 13: "mu", 15: "tau", 22: "gamma", 111: "pi0", 211: "pi", 2212: "p", 2112: "n", 321: "K"}
out, path = sys.argv[1], sys.argv[2]
r = Reader(path)
rows = []
for f in r.get("events"):
    tj = TruthJoin(f)
    mcs = tj.mcs
    if mcs is None or len(mcs) == 0:
        continue
    cache = {}

    def truth_of(idx):
        """The truth particle an MC index belongs to (primary, or a tau's direct daughter)."""
        if idx in cache:
            return cache[idx]
        p, chain = mcs[idx], [idx]
        for _ in range(200):
            par = p.getParents()
            if p.getGeneratorStatus() == 1 or len(par) == 0:
                break
            p = par[0]; chain.append(p.getObjectID().index)
        t = chain[-1]
        if abs(mcs[t].getPDG()) == 15 and len(chain) >= 2:
            t = chain[-2]          # the tau's direct daughter on this chain
        for c in chain:
            cache[c] = t
        return t

    def clu_truth(cl):
        acc = {}
        for h in cl.getHits():
            for idx, e in tj.cell_truth(h.getCellID()).items():
                t = truth_of(idx)
                acc[t] = acc.get(t, 0.0) + e
        return acc

    tot = {}
    for coll in CLUSTER_COLLS:
        for cl in f.get(coll):
            for t, e in clu_truth(cl).items():
                tot[t] = tot.get(t, 0.0) + e
    if not tot:
        continue
    etot = sum(tot.values())
    had = f.get("HadronicClusters")
    clusters = []          # (acc, cluster)
    pur_num = pur_den = 0.0
    for hc in had:
        acc = {}
        for cl in hc.getClusters():
            for t, e in clu_truth(cl).items():
                acc[t] = acc.get(t, 0.0) + e
        clusters.append((acc, hc))
        s = sum(acc.values())
        if s > 0:
            pur_num += hc.getEnergy() * max(acc.values()) / s
            pur_den += hc.getEnergy()
    pdg = lambda t: abs(mcs[t].getPDG())
    best = {}
    for k, (acc, _) in enumerate(clusters):
        for t, e in acc.items():
            if e > best.get(t, (-1, 0.0))[1]:
                best[t] = (k, e)
    comp_num = comp_den = 0.0
    visible = [t for t in tot if tot[t] >= 0.02 * etot and pdg(t) != 13]
    for t in visible:
        comp_den += tot[t]
        comp_num += best.get(t, (-1, 0.0))[1]
    # a particle is separated when it dominates its best cluster (so no other particle can) and
    # holds > 50 % of its energy there; a pi0 (its two photons are one truth particle but two
    # showers) only has to dominate
    sep_by = {}
    for t in visible:
        k, e = best.get(t, (-1, 0.0))
        frac_ok = pdg(t) == 111 or e > 0.5 * tot[t]
        ok = k >= 0 and frac_ok and max(clusters[k][0], key=clusters[k][0].get) == t
        sep_by.setdefault(NAME.get(pdg(t), str(pdg(t))), []).append(int(ok))
    flags = [x for v in sep_by.values() for x in v]
    sep = int(all(flags)) if flags else 0
    conf = {}
    for i in visible:
        for j in visible:
            if i == j or j not in best:
                continue
            key = f"{NAME.get(pdg(i), str(pdg(i)))}->{NAME.get(pdg(j), str(pdg(j)))}"
            conf[key] = conf.get(key, 0.0) + clusters[best[j][0]][0].get(i, 0.0) / tot[i]
    edth = None
    for t in visible:
        if mcs[t].getPDG() == 11 and t in best:
            sp = list(clusters[best[t][0]][1].getShapeParameters())
            if len(sp) > 6:
                m = mcs[t].getMomentum()
                pn = math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2)
                c = (m.x * sp[4] + m.y * sp[5] + m.z * sp[6]) / max(1e-9, pn * math.sqrt(sp[4] ** 2 + sp[5] ** 2 + sp[6] ** 2))
                edth = 1e3 * math.acos(max(-1.0, min(1.0, c)))
    channel = None
    for p in mcs:
        if abs(p.getPDG()) == 15 and p.getGeneratorStatus() == 1:
            ds = {abs(d.getPDG()) for d in p.getDaughters()}
            channel = "e" if 11 in ds else ("mu" if 13 in ds else "had")
    rows.append(dict(pur_num=pur_num, pur_den=pur_den, comp_num=comp_num, comp_den=comp_den, sep=sep,
                     sep_frac=sum(flags) / max(1, len(flags)), sep_by=sep_by,
                     n3d=len(clusters), nvis=len(visible), conf=conf, edth=edth, channel=channel,
                     uncl=1.0 - sum(sum(a.values()) for a, _ in clusters) / etot))
pn = sum(x["pur_num"] for x in rows); pd = sum(x["pur_den"] for x in rows)
cn = sum(x["comp_num"] for x in rows); cd = sum(x["comp_den"] for x in rows)
pu, co = pn / max(pd, 1e-9), cn / max(cd, 1e-9)
summary = dict(events=len(rows), purity=pu, completeness=co, f1=2 * pu * co / max(pu + co, 1e-9),
               separated=sum(x["sep"] for x in rows) / max(1, len(rows)),
               particles_separated=sum(x["sep_frac"] for x in rows) / max(1, len(rows)))
by = {}
for x in rows:
    for k, v in x["sep_by"].items():
        by.setdefault(k, []).extend(v)
summary["separated_by_type"] = {k: sum(v) / len(v) for k, v in by.items()}
json.dump(dict(summary=summary, events=rows), open(out, "w"))
print(json.dumps(summary))
