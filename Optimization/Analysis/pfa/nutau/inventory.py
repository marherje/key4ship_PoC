"""Event inventory: is every visible particle of an event reconstructed as an object of its own?

Reads the PFA output of a sample kept by run_pfa_keep.sh (pfa_<alg>.edm4hep.root: the ACTS
tracks, the 3D clusters HadronicClusters, the strip measurements and the MC truth) and
attributes every hit to a truth particle as topo_eval.py does: the generated primary it descends
from, or -- under a tau -- the tau's direct daughter, so the tau's decay products are judged as
the particles they are (needs keepAllParticles: the topology T7). Per visible particle (at least
2 % of the event's clustered energy, as topo_eval.py):
  * cluster: separated as in topo_eval.py -- it dominates its best 3D cluster and holds > 50 %
    of its energy there (a pi0 only has to dominate);
  * track:   an ACTS track (any collection) whose hits it dominates (> 50 % of their energy);
  * found:   a cluster for e/gamma/pi0, a track or a cluster for the others.
For the tau: decay channel, flight length, and the impact parameter (IP) of its charged
daughters at the true primary vertex, against the primary charged particles as a control:
  ip_true    from the MC kinematics alone (decay point and direction), no detector;
  ip_oracle  a fit to the strip hits the particle itself dominates (its own deposits, not its
             secondaries') in the first planes: the detector's limit (strips + scattering);
  ip_reco    a fit to the first hits of its matched ACTS track (hits the tracker assigned).
A fitted IP is a straight line per strip view (plane 0 measures x, plane 1 y) through the first
NFIT SiTarget hits after the vertex, extrapolated to the vertex z.

    inventory.py <out.json> <pfa file> [<pfa file> ...]
"""
import json, math, os, sys
import numpy as np
import ROOT
from podio.root_io import Reader

ROOT.gErrorIgnoreLevel = ROOT.kError
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from pfa_truth import TruthJoin  # noqa: E402

NFIT = int(os.environ.get("NFIT", "3"))
MAXEV = int(os.environ.get("MAXEV", "-1"))
TRACKS = ("GlobalTracks", "SiTargetTracks", "SiPadTracks", "MTCTracks")
NEUTRINOS = {12, 14, 16}
EM = {11, 22, 111}
CHARGED_HADRONS = {211, 321, 2212}


def kind(pdg):
    a = abs(pdg)
    if a in EM:
        return "em"
    if a == 13:
        return "mu"
    if a in CHARGED_HADRONS:
        return "charged_hadron"
    return "neutral_hadron"


def truth_map(mcs):
    """MC index -> truth particle: the primary, or the tau's direct daughter (topo_eval.py)."""
    cache = {}

    def truth_of(idx):
        if idx in cache:
            return cache[idx]
        p, chain = mcs[idx], [idx]
        for _ in range(200):
            par = p.getParents()
            if p.getGeneratorStatus() == 1 or len(par) == 0:
                break
            p = par[0]
            chain.append(p.getObjectID().index)
        t = chain[-1]
        if abs(mcs[t].getPDG()) == 15 and len(chain) >= 2:
            t = chain[-2]
        for c in chain:
            cache[c] = t
        return t
    return truth_of


def fit_ip(hits, vtx, z_si_end):
    """IP [mm] at the vertex of a line per view through the first NFIT SiTarget hits."""
    views = {0: [], 1: []}
    for h in hits:
        p = h.getPosition()
        if p.z < vtx[2] or p.z > z_si_end:
            continue
        plane = (h.getCellID() >> 20) & 1
        views[plane].append((p.z, p.x if plane == 0 else p.y))
    ip = []
    for plane, pts in views.items():
        pts = sorted(pts)[:NFIT]
        if len(pts) < 2:
            return None
        z, u = np.array(pts).T
        a, b = np.polyfit(z - vtx[2], u, 1)
        ip.append(b - vtx[plane])
    return float(math.hypot(*ip))


def true_ip(p, vtx):
    """Distance [mm] at the vertex z between the particle's straight line and the vertex."""
    v, m = p.getVertex(), p.getMomentum()
    if m.z <= 0:
        return None
    dz = vtx[2] - v.z
    return float(math.hypot(v.x + m.x / m.z * dz - vtx[0], v.y + m.y / m.z * dz - vtx[1]))


def process(path):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "../../../../simulation/geometry"))
    from parse_geometry import SNDGeometry
    sample = os.path.dirname(os.path.dirname(os.path.abspath(path)))
    c = SNDGeometry(os.path.join(sample, "../../geometry.xml")).constants
    z_si_end = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2

    parts, taus, events = [], [], []
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == MAXEV:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        truth_of = truth_map(mcs)

        def acc_of(hits, acc):
            for h in hits:
                for idx, e in tj.cell_truth(h.getCellID()).items():
                    t = truth_of(idx)
                    acc[t] = acc.get(t, 0.0) + e
            return acc
        # 3D clusters, by truth particle
        clusters, tot = [], {}
        for hc in f.get("HadronicClusters"):
            acc = {}
            for cl in hc.getClusters():
                acc_of(cl.getHits(), acc)
            clusters.append(acc)
            for t, e in acc.items():
                tot[t] = tot.get(t, 0.0) + e
        if not tot:
            continue
        etot = sum(tot.values())
        best = {}
        for k, acc in enumerate(clusters):
            for t, e in acc.items():
                if e > best.get(t, (-1, 0.0))[1]:
                    best[t] = (k, e)
        # tracks, by truth particle: the one with most hits among those it dominates
        track_of = {}
        for coll in TRACKS:
            for trk in f.get(coll):
                hits = list(trk.getTrackerHits())
                acc = acc_of(hits, {})
                if not acc:
                    continue
                t = max(acc, key=acc.get)
                if acc[t] > 0.5 * sum(acc.values()) and len(hits) > len(track_of.get(t, [])):
                    track_of[t] = hits
        # strip measurements each particle itself dominates (its own deposits: oracle IP)
        own = {}
        for h in f.get("SiTargetMeasurements"):
            d = tj.cell_truth(h.getCellID())
            if d:
                own.setdefault(max(d, key=d.get), []).append(h)
        prim = [p for p in mcs if p.getGeneratorStatus() == 1]
        v = prim[0].getVertex()
        vtx = (v.x, v.y, v.z)
        visible = [t for t in tot if tot[t] >= 0.02 * etot]
        ev_ok = True
        for t in visible:
            p = mcs[t]
            k = kind(p.getPDG())
            role = "tau" if len(p.getParents()) and abs(p.getParents()[0].getPDG()) == 15 else "primary"
            kb, eb = best.get(t, (-1, 0.0))
            has_c = kb >= 0 and max(clusters[kb], key=clusters[kb].get) == t and (
                abs(p.getPDG()) == 111 or eb > 0.5 * tot[t])
            has_t = t in track_of
            found = has_c if k == "em" else (has_t or has_c)
            charged = abs(p.getCharge()) > 0
            parts.append(dict(
                pdg=int(p.getPDG()), kind=k, role=role, E=p.getEnergy(), track=has_t,
                cluster=has_c, found=found, charged=charged,
                ip_true=true_ip(p, vtx) if charged else None,
                ip_oracle=fit_ip(own.get(t, []), vtx, z_si_end) if charged else None,
                ip_reco=fit_ip(track_of[t], vtx, z_si_end) if charged and has_t else None))
            if k != "mu" and not found:
                ev_ok = False
        events.append(ev_ok)
        for p in prim:
            if abs(p.getPDG()) != 15:
                continue
            d = [x for x in p.getDaughters() if abs(x.getPDG()) not in NEUTRINOS]
            pdgs = [abs(x.getPDG()) for x in d]
            ch = sum(1 for x in pdgs if x in CHARGED_HADRONS)
            chan = "e" if 11 in pdgs else "mu" if 13 in pdgs else f"{ch}h"
            e0, e1 = p.getVertex(), p.getEndpoint()
            mine = [q for q in parts[len(parts) - len(visible):] if q["role"] == "tau"]
            taus.append(dict(channel=chan, flight_mm=math.dist((e0.x, e0.y, e0.z), (e1.x, e1.y, e1.z)),
                             found=bool(mine) and all(q["found"] for q in mine)))
    return parts, taus, events


def main():
    out, samples = sys.argv[1], sys.argv[2:]
    parts, taus, events = [], [], []
    for s in samples:
        a, b, c = process(s)
        parts += a; taus += b; events += c
        print(f"{s}: {len(c)} events", flush=True)
    json.dump(dict(parts=parts, taus=taus, events=events), open(out, "w"))
    big = parts
    print(f"\nvisible particles: {len(big)}; events {len(events)}")
    print(f"events with every visible particle found (muons aside): {np.mean(events):.3f}")
    print(f"{'role':8s} {'kind':16s} {'n':>6s} {'found':>7s} {'track':>7s} {'cluster':>8s}")
    for role in ("primary", "tau"):
        for k in ("mu", "charged_hadron", "em", "neutral_hadron"):
            s = [p for p in big if p["role"] == role and p["kind"] == k]
            if s:
                print(f"{role:8s} {k:16s} {len(s):6d} {np.mean([p['found'] for p in s]):7.3f} "
                      f"{np.mean([p['track'] for p in s]):7.3f} {np.mean([p['cluster'] for p in s]):8.3f}")
    print("\ntau channels:", {c: sum(1 for t in taus if t["channel"] == c) for c in sorted({t["channel"] for t in taus})})
    fl = np.array([t["flight_mm"] for t in taus])
    print(f"tau flight [mm]: median {np.median(fl):.2f}, q90 {np.quantile(fl, 0.9):.2f}")
    print(f"\nimpact parameter at the true primary vertex [um] (median / q68 / fraction > 100 um):")
    for role in ("tau", "primary"):
        for k in ("charged_hadron", "mu", "em"):
            row = []
            for key in ("ip_true", "ip_oracle", "ip_reco"):
                x = np.array([p[key] for p in parts if p["role"] == role and p["kind"] == k
                              and p[key] is not None])
                row.append(f"{key} {len(x):4d}: {1e3*np.median(x):6.0f} {1e3*np.quantile(x, 0.68):6.0f} "
                           f"{np.mean(x > 0.1):5.2f}" if len(x) else f"{key}    -")
            print(f"  {role:8s} {k:15s} " + " | ".join(row))


if __name__ == "__main__":
    main()
