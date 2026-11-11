"""Per-event records for the reconstruction-ceiling table (Table 1), the tau kink and the
lepton/hadron split, written as JSON lines so that several samples can be merged and every
number bootstrapped (table1_summary.py).

One pass over a PFA output (pfa_seq.edm4hep.root, which keeps the tracks, the measurements and
the MC truth of its input) plus the two EventPFA ntuples (vertex from the clusters / from the
tracker). Events: true vertex in the HGC (SiTarget). For each event:

  vtx     offsets reco - true [mm] of the primary vertex for
            classical  the PFA's calorimetric vertex (VertexMode "clusters", first cluster layer);
            current    the PFA with the tracker's vertex from the strip hits (VertexMode "tracker");
            hard       pure-hit oracle: lines through the first NFIT cells per view each charged
                       primary crossed itself, cells owned by the dominant (folded) particle;
            frac       fractional oracle: the same lines, cells weighted by E_k / E_cell;
  ip      impact parameters [mm] of charged primaries (p > PMIN) to the true vertex:
            current    lines through the first hits of the tracks a particle owns (its own deposits
                       in >= 50 % of the track's SiTarget hits, as own_hit_eff.py);
            hard/frac  the oracle lines;
  energy  per detector: deposited energy, the part in cells shared by > 1 particle, and the part
          credited to the wrong particle by pure-hit truth, by the classical reconstruction (muon
          corridor + one hadronic system) and by the current PFA (3D clusters + muon corridor),
          plus what the PFA leaves in no object;
  tail    per level: particles with >= MIN_SHARE of the visible energy, and how many get their
          energy wrong by > TAIL;
  lepton  (CC) deposited energy of the lepton / tau visible products, and its part in cells shared
          with the hadronic system;
  kink    (nu_tau CC) tau flight length, true IP of the charged tau daughters, their oracle IP to a
          vertex fitted to the PROMPT particles' oracle lines only, and the prompt particles'
          oracle IPs to that vertex.

Particles: the Key4hep-like set of truth_comparison.target_map (generator particles plus their
decay products; every other Geant4 secondary folded into its ancestor).

    table1_events.py <pfa_seq.edm4hep.root> <ShipPFA_clusters.root> <ShipPFA_tracker.root>
                     <geometry.xml> <out.jsonl> [MAXEV]
"""
import collections
import json
import math
import os
import sys

import numpy as np
from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "../../../../simulation/geometry"))
from pfa_truth import TruthJoin  # noqa: E402
from inventory import NEUTRINOS  # noqa: E402
from tracks_eval import MEAS, PMIN, RCUT, category, lines_of, robust_vertex  # noqa: E402
from truth_comparison import MIN_SHARE, TAIL, from_vertex, ip, lines, target_map  # noqa: E402
from kink_estimate import true_ip  # noqa: E402
from reco_energy_assignment import object_cells  # noqa: E402

DETS = (("SiTargetCaloHits", "HGC"), ("SiPadCaloHits", "MGC"), ("MTCSciFiCaloHits", "MTC"))


def pfa_vertices(path):
    import ROOT
    d = ROOT.RDataFrame("EventPFA", path).AsNumpy(
        ["window_id", "vtx_source", "vtx_reco_x", "vtx_reco_y", "vtx_reco_z"])
    out = {}
    for i, w in enumerate(d["window_id"]):
        if d["vtx_source"][i] > 0 and math.isfinite(d["vtx_reco_z"][i]):
            out[int(w)] = (float(d["vtx_reco_x"][i]), float(d["vtx_reco_y"][i]), float(d["vtx_reco_z"][i]))
    return out


def lepton_set(tj, truth_of):
    lep = tj.primary_lepton()
    if lep is None:
        return set()
    if abs(lep.getPDG()) != 15:
        return {truth_of(tj.index_of(lep))}
    return {truth_of(d.getObjectID().index) for d in lep.getDaughters() if abs(d.getPDG()) not in NEUTRINOS}


def credit(objects, cell_w):
    """Each object (cellIDs) to its dominant particle: (wrong energy per cell det, clustered set,
    reconstructed energy per particle)."""
    clustered, e_reco, wrong = set(), collections.Counter(), collections.Counter()
    for cells in objects:
        cells = [c for c in set(cells) if c in cell_w and c not in clustered]
        if not cells:
            continue
        clustered.update(cells)
        acc = collections.Counter()
        for c in cells:
            acc.update(cell_w[c][1])
        owner = max(acc, key=acc.get)
        e_reco[owner] += sum(acc.values())
        for c in cells:
            det, w = cell_w[c]
            wrong[det] += sum(w.values()) - w.get(owner, 0.0)
    return wrong, clustered, e_reco


def credit_groups(objects, cell_w, L):
    """The lepton / hadronic-system split of objects: each object goes to the group (lepton set L
    or everything else) holding most of its energy. Returns (energy of the other group per det,
    reconstructed lepton energy)."""
    clustered, wrong, e_lep = set(), collections.Counter(), 0.0
    for cells in objects:
        cells = [c for c in set(cells) if c in cell_w and c not in clustered]
        if not cells:
            continue
        clustered.update(cells)
        el = sum(sum(w.get(k, 0.0) for k in L) for c in cells for w in (cell_w[c][1],))
        et = sum(sum(cell_w[c][1].values()) for c in cells)
        lep = el > et - el
        if lep:
            e_lep += et
        for c in cells:
            det, w = cell_w[c]
            cl = sum(w.get(k, 0.0) for k in L)
            wrong[det] += (sum(w.values()) - cl) if lep else cl
    return wrong, e_lep


def tail_of(e_true, e_reco):
    evis = sum(e_true.values())
    big = [k for k, e in e_true.items() if e >= MIN_SHARE * evis]
    return [len(big), sum(abs(e_reco.get(k, 0.0) - e_true[k]) / e_true[k] > TAIL for k in big)]


def main():
    pfa, shp_clu, shp_trk, compact, out = sys.argv[1:6]
    maxev = int(sys.argv[6]) if len(sys.argv) > 6 else -1
    from parse_geometry import SNDGeometry
    c = SNDGeometry(compact).constants
    zs0 = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    zs1 = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2
    v_clu, v_trk = pfa_vertices(shp_clu), pfa_vertices(shp_trk)
    tag = os.environ.get("SAMPLE_TAG", os.path.basename(os.path.dirname(os.path.abspath(pfa))))

    with open(out, "w") as fo:
        for iev, f in enumerate(Reader(pfa).get("events")):
            if iev == maxev:
                break
            tj = TruthJoin(f)
            mcs = tj.mcs
            if mcs is None or len(mcs) == 0:
                continue
            v0 = [p for p in mcs if p.getGeneratorStatus() == 1][0].getVertex()
            pv = np.array([v0.x, v0.y, v0.z])
            if not (zs0 <= pv[2] <= zs1):
                continue
            lep = tj.primary_lepton()
            rec = {"sample": tag, "ev": iev, "chan": category(tj.neutrino(), lep)}
            target = target_map(mcs)

            # --- cells: raw and folded truth --------------------------------------------
            hard, frac = collections.defaultdict(list), collections.defaultdict(list)
            for cn in MEAS:
                for h in f.get(cn):
                    d = tj.cell_truth(h.getCellID())
                    if not d:
                        continue
                    w = collections.Counter()
                    for k, e in d.items():
                        w[target(k)] += e
                    tot = sum(w.values())
                    if tot <= 0:
                        continue
                    own = max(w, key=w.get)
                    if own in d:
                        hard[own].append((h, 1.0))
                    for k, e in w.items():
                        if k in d:
                            frac[k].append((h, e / tot))
            cell_w = {}
            for coll, det in DETS:
                for h in f.get(coll):
                    cid = h.getCellID()
                    d = tj.cell_truth(cid)
                    if not d:
                        continue
                    w = collections.Counter()
                    for k, e in d.items():
                        w[target(k)] += e
                    if sum(w.values()) > 0:
                        cell_w[cid] = (det, w)

            # --- vertex and IP --------------------------------------------------------------
            def charged_fast(p):
                m = p.getMomentum()
                return (p.getCharge() != 0 and abs(p.getPDG()) not in NEUTRINOS and abs(p.getPDG()) != 15
                        and math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2) >= PMIN)

            prim = [t for t in sorted({target(i) for i in range(len(mcs))})
                    if charged_fast(mcs[t]) and from_vertex(mcs, t, target)]
            vtx, ips = {}, {"hard": [], "frac": [], "current": []}
            for lvl, src in (("hard", hard), ("frac", frac)):
                ls = []
                for t in prim:
                    ln = lines(src.get(t, []), pv[2])
                    if len(ln) == 2:
                        ls.append(ln)
                        ips[lvl].append(round(ip(ln, pv), 5))
                vo, _ = robust_vertex(ls, RCUT["SiTarget"])
                vtx[lvl] = None if vo is None else [round(float(x), 4) for x in (vo - pv)]
            for lvl, src in (("classical", v_clu), ("current", v_trk)):
                v = src.get(iev)
                vtx[lvl] = None if v is None else [round(v[i] - pv[i], 4) for i in range(3)]
            owned = {}
            for cn in ("SiTargetTracks", "GlobalTracks"):
                for t in f.get(cn):
                    hs = [h for h in t.getTrackerHits() if h.getType() == 0]
                    if not hs:
                        continue
                    cnt = collections.Counter(k for h in hs for k in set(tj.cell_truth(h.getCellID())))
                    if not cnt:
                        continue
                    k, n = cnt.most_common(1)[0]
                    if n >= 0.5 * len(hs) and k not in owned:
                        ln = lines_of(hs)
                        if len(ln) == 2:
                            owned[k] = ln
            ips["current"] = [round(ip(owned[t], pv), 5) for t in prim if t in owned]
            rec["vtx"], rec["ip"] = vtx, ips

            # --- energy -----------------------------------------------------------------------
            e_true = collections.Counter()
            for _, w in cell_w.values():
                e_true.update(w)
            energy = {det: {"E": 0.0, "mixed": 0.0, "hard": 0.0, "classical": 0.0, "pfa": 0.0,
                            "pfa_uncl": 0.0} for _, det in DETS}
            e_hard = collections.Counter()
            for det, w in cell_w.values():
                tot = sum(w.values())
                own = max(w, key=w.get)
                energy[det]["E"] += tot
                if len(w) > 1:
                    energy[det]["mixed"] += tot
                energy[det]["hard"] += tot - w[own]
                e_hard[own] += tot
            muon = [cid for cl in f.get("MuonCorridorClusters") for cid in object_cells(cl)]
            mu_set = set(muon)
            wr, _, er_cl = credit([muon, [c for c in cell_w if c not in mu_set]], cell_w)
            for det, x in wr.items():
                energy[det]["classical"] += x
            wr, clus, er_pfa = credit([muon] + [object_cells(cl) for cl in f.get("HadronicClusters")], cell_w)
            for det, x in wr.items():
                energy[det]["pfa"] += x
            for cid, (det, w) in cell_w.items():
                if cid not in clus:
                    energy[det]["pfa_uncl"] += sum(w.values())
            rec["energy"] = {d: {k: round(v, 6) for k, v in e.items()} for d, e in energy.items()}
            rec["tail"] = {"hard": tail_of(e_true, e_hard), "classical": tail_of(e_true, er_cl),
                           "pfa": tail_of(e_true, er_pfa)}

            # --- lepton / hadron split (CC) ---------------------------------------------------
            L = lepton_set(tj, target)
            if L:
                el = sum(w.get(k, 0.0) for _, w in cell_w.values() for k in L)
                els = sum(sum(w.get(k, 0.0) for k in L) for _, w in cell_w.values()
                          if any(k in L for k in w) and any(k not in L for k in w))
                rec["lepton"] = [round(el, 6), round(els, 6)]
                # Lepton (or tau visible products) versus hadronic system: energy credited to the
                # wrong GROUP, per level. Pure-hit oracle: each cell to its dominant particle's group.
                split = {"EL": round(el, 6)}
                hw, hel = collections.Counter(), 0.0
                for det, w in cell_w.values():
                    own = max(w, key=w.get)
                    cl = sum(w.get(k, 0.0) for k in L)
                    if own in L:
                        hel += sum(w.values())
                        hw[det] += sum(w.values()) - cl
                    else:
                        hw[det] += cl
                split["hard"] = {"wrong": {d: round(v, 6) for d, v in hw.items()}, "EL_reco": round(hel, 6)}
                for lvl, objs in (("classical", [muon, [c for c in cell_w if c not in mu_set]]),
                                  ("pfa", [muon] + [object_cells(cl) for cl in f.get("HadronicClusters")])):
                    gw, gel = credit_groups(objs, cell_w, L)
                    split[lvl] = {"wrong": {d: round(v, 6) for d, v in gw.items()}, "EL_reco": round(gel, 6)}
                rec["split"] = split

            # --- tau kink ---------------------------------------------------------------------
            if lep is not None and abs(lep.getPDG()) == 15:
                taud = [d for d in lep.getDaughters() if d.getCharge() != 0 and abs(d.getPDG()) not in NEUTRINOS
                        and math.sqrt(d.getMomentum().x ** 2 + d.getMomentum().y ** 2 + d.getMomentum().z ** 2) >= PMIN]
                k = {"flight": None, "truth": [true_ip(d, pv) for d in taud], "oracle": None, "prompt": None}
                anyd = [d for d in lep.getDaughters() if abs(d.getPDG()) not in NEUTRINOS]
                if anyd:
                    dv = anyd[0].getVertex()
                    k["flight"] = round(float(np.linalg.norm(np.array([dv.x, dv.y, dv.z]) - pv)), 4)
                tidx = {d.getObjectID().index for d in taud}
                pl = []
                for t in prim:
                    if t in tidx:
                        continue
                    ln = lines(hard.get(t, []), pv[2])
                    if len(ln) == 2:
                        pl.append(ln)
                vo, _ = robust_vertex(pl, RCUT["SiTarget"]) if len(pl) >= 2 else (None, None)
                if vo is not None:
                    k["prompt"] = [round(ip(x, vo), 5) for x in pl]
                    k["oracle"] = []
                    for d in taud:
                        ln = lines(hard.get(d.getObjectID().index, []), pv[2])
                        if len(ln) == 2:
                            k["oracle"].append(round(ip(ln, vo), 5))
                k["truth"] = [round(x, 5) for x in k["truth"]]
                rec["kink"] = k
            fo.write(json.dumps(rec) + "\n")
            fo.flush()


if __name__ == "__main__":
    main()
