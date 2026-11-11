"""How much deposited energy the reconstruction gives to the wrong particle.

The reconstruction-side columns of truth_comparison.py's energy table: same events (true vertex
in the SiTarget), same particle set (Key4hep-like, truth_comparison.target_map) and same cell
energies (the true deposits of each measured cell, from the hit contributions), so every column
-- classical, current PFA, pure-hit oracle, fractional oracle -- is directly comparable.

Two reconstructions, from one pass over the file:
  classical    the muon (its corridor clusters) and ONE hadronic system holding every other
               measured cell -- lepton + "jet", no particle separation;
  pfa          the SND-PFA objects: the 3D HadronicClusters (through their layer clusters' hits)
               and the muon corridor clusters.
Each object is credited to the particle holding most of its energy; whatever else it holds is
energy given to the wrong particle. Cells in no object are counted apart (unclustered). Per
event, a particle carrying >= 5 % of the visible energy is "badly reconstructed" when the energy
of the objects credited to it differs from its true deposit by more than 10 % (splitting into
several objects of the same particle is not penalised; merging, misassignment and unclustered
energy are).

    reco_energy_assignment.py <pfa_seq.edm4hep.root> <geometry.xml> [MAXEV]
"""
import collections
import os
import sys

from podio.root_io import Reader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "../../../../simulation/geometry"))
from pfa_truth import TruthJoin  # noqa: E402
from truth_comparison import MIN_SHARE, TAIL, target_map  # noqa: E402

DETS = (("SiTargetCaloHits", "HGC (SiTarget)"), ("SiPadCaloHits", "MGC (SiPad)"),
        ("MTCSciFiCaloHits", "MTC (SciFi)"))
MODES = ("classical", "pfa")


def object_cells(cl):
    """cellIDs of a reconstructed cluster: its own hits, or those of its layer clusters."""
    cells = [h.getCellID() for h in cl.getHits()]
    for sub in cl.getClusters():
        cells += [h.getCellID() for h in sub.getHits()]
    return cells


def account(objects, truth_of_cell, det_of, e_true, est, tail):
    """Credit each object (a list of cellIDs) to its dominant particle and book the errors."""
    clustered, e_reco = set(), collections.Counter()
    for cells in objects:
        cells = [c for c in set(cells) if c in truth_of_cell and c not in clustered]
        if not cells:
            continue
        clustered.update(cells)
        acc = collections.Counter()
        for c in cells:
            acc.update(truth_of_cell[c])
        owner = max(acc, key=acc.get)
        e_reco[owner] += sum(acc.values())
        for c in cells:
            w = truth_of_cell[c]
            est[det_of[c]]["wrong"] += sum(w.values()) - w.get(owner, 0.0)
    for c, w in truth_of_cell.items():
        s = est[det_of[c]]
        s["E"] += sum(w.values())
        if c not in clustered:
            s["unclustered"] += sum(w.values())
    evis = sum(e_true.values())
    big = [k for k, e in e_true.items() if e >= MIN_SHARE * evis]
    if big:
        errs = [abs(e_reco.get(k, 0.0) - e_true[k]) / e_true[k] for k in big]
        tail["events"] += 1
        tail["any_large"] += max(errs) > TAIL
        tail["targets"] += len(big)
        tail["targets_large"] += sum(x > TAIL for x in errs)


def main():
    path, compact = sys.argv[1:3]
    maxev = int(sys.argv[3]) if len(sys.argv) > 3 else -1
    from parse_geometry import SNDGeometry
    c = SNDGeometry(compact).constants
    zs0 = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    zs1 = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2

    est = {m: {lab: collections.Counter() for _, lab in DETS} for m in MODES}
    tail = {m: collections.Counter() for m in MODES}
    nev = 0
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == maxev:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        v0 = [p for p in mcs if p.getGeneratorStatus() == 1][0].getVertex()
        if not (zs0 <= v0.z <= zs1):
            continue
        nev += 1
        target = target_map(mcs)

        det_of, truth_of_cell = {}, {}
        for coll, lab in DETS:
            for h in f.get(coll):
                cid = h.getCellID()
                d = tj.cell_truth(cid)
                if not d:
                    continue
                w = collections.Counter()
                for k, e in d.items():
                    w[target(k)] += e
                det_of[cid] = lab
                truth_of_cell[cid] = w
        e_true = collections.Counter()
        for w in truth_of_cell.values():
            e_true.update(w)

        muon = [cid for cl in f.get("MuonCorridorClusters") for cid in object_cells(cl)]
        mu_set = set(muon)
        rest = [cid for cid in truth_of_cell if cid not in mu_set]
        account([muon, rest], truth_of_cell, det_of, e_true, est["classical"], tail["classical"])
        objs = [muon] + [object_cells(cl) for cl in f.get("HadronicClusters")]
        account(objs, truth_of_cell, det_of, e_true, est["pfa"], tail["pfa"])

    print(f"{path}\nSiTarget-vertex events {nev}")
    for m in MODES:
        print(f"[{m}] deposited energy in measured cells:")
        for lab, s in est[m].items():
            if s["E"] > 0:
                print(f"  {lab:15s} given to the wrong particle {s['wrong'] / s['E']:.3f}"
                      f"   not in any reconstructed object {s['unclustered'] / s['E']:.3f}")
        t = tail[m]
        if t["events"]:
            print(f"  per event (particles with >= {MIN_SHARE:.0%} of the visible energy): energy wrong"
                  f" by > {TAIL:.0%} for some particle in {t['any_large'] / t['events']:.3f} of events;"
                  f" per particle {t['targets_large'] / t['targets']:.3f}")


if __name__ == "__main__":
    main()
