"""Could the tau decay kink be seen? Impact parameters of tau daughters vs prompt particles.

For nu_tau CC interactions with the true vertex in the HGC (SiTarget): the tau flight length and
the impact parameter (IP) of each charged tau daughter with respect to the primary vertex, at three
levels, against the same quantity for prompt charged primaries (generator particles that are not
tau daughters), which have no kink and set the background:

  truth    true IP: the daughter's straight line (production point, momentum) to the true vertex;
  oracle   pure-hit oracle (truth_comparison.py): straight lines through the first NFIT cells
           per view that each particle crossed itself; the primary vertex is a robust fit of the
           PROMPT particles' lines only (>= 2 needed), as a reconstruction would have to find it;
  reco     current reconstruction: lines through the first NFIT hits per view of the written
           tracks that a particle owns (its own deposits in >= 50 % of the track's SiTarget hits,
           as own_hit_eff.py), IP to the true vertex (optimistic: no vertex error).

A kink tag is IP > cut, the cut chosen so that only 5 % (1 %) of prompt particles pass at that
level. Reported: tau-daughter efficiency and the fraction of events with at least one tagged
tau daughter, by tau decay channel.

    kink_estimate.py <tracks_seq.edm4hep.root> <geometry.xml> [MAXEV]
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
from inventory import NEUTRINOS  # noqa: E402
from tracks_eval import MEAS, PMIN, RCUT, category, lines_of, robust_vertex  # noqa: E402
from truth_comparison import ip, lines, target_map  # noqa: E402


def true_ip(p, pv):
    v, m = p.getVertex(), p.getMomentum()
    d = np.array([v.x, v.y, v.z]) - pv
    u = np.array([m.x, m.y, m.z])
    u = u / np.linalg.norm(u)
    return float(np.linalg.norm(np.cross(d, u)))


def main():
    path, compact = sys.argv[1:3]
    maxev = int(sys.argv[3]) if len(sys.argv) > 3 else -1
    from parse_geometry import SNDGeometry
    c = SNDGeometry(compact).constants
    zs0 = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    zs1 = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2

    flight = []
    ipv = {lvl: {"tau": [], "prompt": []} for lvl in ("truth", "oracle", "reco")}
    ev_tau = collections.defaultdict(list)   # level -> [(event key, channel, [daughter IPs])]
    nev = 0
    for iev, f in enumerate(Reader(path).get("events")):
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
        if lep is None or abs(lep.getPDG()) != 15:
            continue
        nev += 1
        chan = category(tj.neutrino(), lep)
        target = target_map(mcs)

        def charged_fast(p):
            m = p.getMomentum()
            return (p.getCharge() != 0 and abs(p.getPDG()) not in NEUTRINOS
                    and math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2) >= PMIN)

        taud = [d for d in lep.getDaughters() if charged_fast(d)]
        if taud:
            dv = taud[0].getVertex()
            flight.append(float(np.linalg.norm(np.array([dv.x, dv.y, dv.z]) - pv)))
        tau_idx = {d.getObjectID().index for d in taud}
        prompt = [i for i, p in enumerate(mcs) if p.getGeneratorStatus() == 1 and abs(p.getPDG()) != 15
                  and i not in tau_idx and charged_fast(p)]

        # truth
        ipv["truth"]["tau"] += [true_ip(d, pv) for d in taud]
        ipv["truth"]["prompt"] += [true_ip(mcs[i], pv) for i in prompt]
        ev_tau["truth"].append((chan, [true_ip(d, pv) for d in taud]))

        # oracle: pure-hit cells per particle, its own deposits only
        hard = collections.defaultdict(list)
        for cn in MEAS:
            for h in f.get(cn):
                d = tj.cell_truth(h.getCellID())
                if not d:
                    continue
                w = collections.Counter()
                for k, e in d.items():
                    w[target(k)] += e
                own = max(w, key=w.get)
                if own in d:
                    hard[own].append((h, 1.0))
        zmin = pv[2]
        pl = [lines(hard.get(i, []), zmin) for i in prompt]
        pl = [x for x in pl if len(x) == 2]
        vo, _ = robust_vertex(pl, RCUT["SiTarget"]) if len(pl) >= 2 else (None, None)
        if vo is not None:
            for x in pl:
                ipv["oracle"]["prompt"].append(ip(x, vo))
            tips = []
            for dd in taud:
                lt = lines(hard.get(dd.getObjectID().index, []), zmin)
                if len(lt) == 2:
                    tips.append(ip(lt, vo))
            ipv["oracle"]["tau"] += tips
            ev_tau["oracle"].append((chan, tips))

        # reco: tracks owned by a particle
        owned = {}
        for cn in ("SiTargetTracks", "GlobalTracks"):
            for t in f.get(cn):
                hs = [h for h in t.getTrackerHits() if h.getType() == 0]
                if not hs:
                    continue
                # Owned by a particle's OWN hits (raw identity, as own_hit_eff.py): a track built
                # from a secondary's hits does not point at the vertex and is not the particle's.
                cnt = collections.Counter(k for h in hs for k in set(tj.cell_truth(h.getCellID())))
                if not cnt:
                    continue
                k, n = cnt.most_common(1)[0]
                if n >= 0.5 * len(hs) and k not in owned:
                    ln = lines_of(hs)
                    if len(ln) == 2:
                        owned[k] = ln
        ipv["reco"]["prompt"] += [ip(owned[i], pv) for i in prompt if i in owned]
        tips = [ip(owned[d.getObjectID().index], pv) for d in taud if d.getObjectID().index in owned]
        ipv["reco"]["tau"] += tips
        ev_tau["reco"].append((chan, tips))

    fl = np.array(flight)
    print(f"{path}\nnu_tau CC events with the true vertex in the HGC: {nev}")
    if len(fl):
        print(f"tau flight length [mm]: median {np.median(fl):.2f}, mean {fl.mean():.2f}; "
              f"> 1 mm {np.mean(fl > 1):.2f}, > 3 mm {np.mean(fl > 3):.2f}")
    for lvl in ("truth", "oracle", "reco"):
        tau, pr = np.array(ipv[lvl]["tau"]), np.array(ipv[lvl]["prompt"])
        if len(tau) == 0 or len(pr) == 0:
            print(f"[{lvl}] no entries")
            continue
        print(f"[{lvl}] IP [mm] tau daughters n={len(tau)} median {np.median(tau):.3f} | prompt n={len(pr)} "
              f"median {np.median(pr):.3f}")
        for mis in ((0.05, 0.01) if lvl != "truth" else (None,)):
            cut = float(np.quantile(pr, 1 - mis)) if lvl != "truth" else 0.01
            eff = np.mean(tau > cut)
            evs = ev_tau[lvl]
            by = collections.defaultdict(list)
            for ch, ips in evs:
                by[ch].append(any(x > cut for x in ips))
                by["all nu_tau CC"].append(any(x > cut for x in ips))
            chans = " ".join(f"{ch} {np.mean(v):.2f}" for ch, v in sorted(by.items()))
            lab = f"prompt pass {mis:.0%}" if lvl != "truth" else "cut 10 um (no resolution)"
            print(f"   {lab:22s} cut {cut:.3f} mm: tau-daughter eff {eff:.2f}; events tagged: {chans}")


if __name__ == "__main__":
    main()
