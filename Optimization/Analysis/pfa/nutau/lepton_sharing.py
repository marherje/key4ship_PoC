"""Does a hit-level energy SHARING matter for the lepton / hadronic-system split?

For neutrino physics the reconstruction targets are the visible particles of the primary
interaction (secondaries folded onto them, tracks_eval/inventory.truth_map): the charged
lepton -- or, for nu_tau CC, the tau's visible decay products -- and the hadronic system.
E_had and the missing p_T of the whole visible system do not depend on which hadron gets a
deposit; what does is the split between the lepton (tau system) and the rest. Here that split
is computed per event from the exact Geant4 sharing and from an ideal HARD assignment (each
measured cell entirely to its dominant folded particle), and compared:

  shared      share of the lepton's deposited energy in cells where hadrons also deposited;
  dE_L        relative error of the lepton energy under the hard assignment;
  dE_H        relative error of the hadronic-system energy;
  dpT_L       relative error of the lepton transverse momentum, built from the cells as
              E * direction from the true vertex, per strip view (SiPad pads give both);
  dphi        error on the azimuthal angle between lepton and hadronic system [deg].

Deposited energies in the MEASURED cells only (SiTarget, SiPad, MTC SciFi; no MTC tiles, no
calibration): ratios, not physics energies. NC events have no lepton and are skipped.

    lepton_sharing.py <tracks_seq.edm4hep.root> <geometry.xml> [MAXEV]   env: ZONE (SiTarget|fid)
"""
import collections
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
from inventory import truth_map, NEUTRINOS  # noqa: E402
from tracks_eval import MEAS, category, points  # noqa: E402

ZONE = os.environ.get("ZONE", "SiTarget")


def lepton_set(tj, truth_of):
    """Folded indices of the lepton (e/mu CC) or of the tau's visible decay products."""
    lep = tj.primary_lepton()
    if lep is None:
        return set()
    if abs(lep.getPDG()) != 15:
        return {truth_of(tj.index_of(lep))}
    return {truth_of(d.getObjectID().index) for d in lep.getDaughters()
            if abs(d.getPDG()) not in NEUTRINOS}


def pt_vec(cells, vtx):
    """Transverse vector sum(E * unit direction from the vertex), per view."""
    p = np.zeros(2)
    for pts, e in cells:
        for v, z, u in pts:
            dz, du = z - vtx[2], u - vtx[v]
            r = math.hypot(dz, du)
            if dz > 0 and r > 0:
                p[v] += e / len(pts) * du / r
    return p


def rel(a, b):
    return abs(a - b) / b if b > 0 else float("nan")


def main():
    path, compact = sys.argv[1:3]
    maxev = int(sys.argv[3]) if len(sys.argv) > 3 else -1
    from parse_geometry import SNDGeometry
    c = SNDGeometry(compact).constants
    z0 = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    z1 = (c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2 if ZONE == "SiTarget"
          else c["SiPad_z_position"] + c["SiPad_dim_z"] / 2)

    rows = collections.defaultdict(list)
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == maxev:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        v0 = [p for p in mcs if p.getGeneratorStatus() == 1][0].getVertex()
        vtx = np.array([v0.x, v0.y, v0.z])
        if not (z0 <= vtx[2] <= z1):
            continue
        cat = category(tj.neutrino(), tj.primary_lepton())
        truth_of = truth_map(mcs)
        L = lepton_set(tj, truth_of)
        if not L:
            continue
        true_L, true_H, hard_L, hard_H = [], [], [], []
        eL_shared = 0.0
        for cn in MEAS:
            for h in f.get(cn):
                d = tj.cell_truth(h.getCellID())
                pts = points(h)
                if not d or not pts:
                    continue
                fold = collections.Counter()
                for k, e in d.items():
                    fold[truth_of(k)] += e
                eL = sum(e for k, e in fold.items() if k in L)
                eH = sum(e for k, e in fold.items() if k not in L)
                tot = eL + eH
                if tot <= 0:
                    continue
                true_L.append((pts, eL))
                true_H.append((pts, eH))
                dom = max(fold, key=fold.get)
                (hard_L if dom in L else hard_H).append((pts, tot))
                if eL > 0 and eH > 0:
                    eL_shared += eL
        EL, EH = sum(e for _, e in true_L), sum(e for _, e in true_H)
        if EL <= 0 or EH <= 0:
            continue
        hEL, hEH = sum(e for _, e in hard_L), sum(e for _, e in hard_H)
        pL, pH = pt_vec(true_L, vtx), pt_vec(true_H, vtx)
        qL, qH = pt_vec(hard_L, vtx), pt_vec(hard_H, vtx)
        ang = lambda a, b: math.degrees(abs((math.atan2(a[1], a[0]) - math.atan2(b[1], b[0]) + math.pi)
                                            % (2 * math.pi) - math.pi))
        row = (eL_shared / EL, rel(hEL, EL), rel(hEH, EH),
               rel(np.linalg.norm(qL), np.linalg.norm(pL)), abs(ang(qL, qH) - ang(pL, pH)))
        rows[cat].append(row)
        rows["all CC"].append(row)

    print(f"{path}\nzone {ZONE}; lepton = e/mu (CC) or the tau's visible decay products; hard = "
          f"each measured cell to its dominant folded particle")
    print(f"  {'category':10s} {'n':>5s}  {'shared':>14s}  {'|dE_L|/E_L':>18s}  {'|dE_H|/E_H':>11s}"
          f"  {'|dpT_L|/pT_L':>18s}  {'|d dphi| [deg]':>16s}")
    print(f"  {'':10s} {'':>5s}  {'mean   p90':>14s}  {'median  >5% evts':>18s}  {'median':>11s}"
          f"  {'median  >10% evts':>18s}  {'median     p90':>16s}")
    order = ["all CC", "numu_cc", "nue_cc", "tau->mu", "tau->e", "tau->h", "tau->3h", "nutau_cc"]
    for cat in order + sorted(set(rows) - set(order)):
        if cat not in rows:
            continue
        a = np.array(rows[cat], dtype=float)
        print(f"  {cat:10s} {len(a):5d}  {np.nanmean(a[:, 0]):6.3f} {np.nanquantile(a[:, 0], .9):6.3f}"
              f"  {np.nanmedian(a[:, 1]):7.3f} {np.nanmean(a[:, 1] > .05):9.2f}"
              f"  {np.nanmedian(a[:, 2]):11.3f}"
              f"  {np.nanmedian(a[:, 3]):7.3f} {np.nanmean(a[:, 3] > .10):9.2f}"
              f"  {np.nanmedian(a[:, 4]):7.2f} {np.nanquantile(a[:, 4], .9):7.2f}")


if __name__ == "__main__":
    main()
