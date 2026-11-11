"""What the ACTS tracks deliver for the physics objectives: efficiency, a track vertex, prongs.

Reads job4's output (tracks_seq.edm4hep.root: tracks with their hits, the measurements and the
MC truth), so no PFA run is needed. Truth particles are the generated primaries, or -- under a
tau -- the tau's direct daughters (inventory.py's truth_map, which also folds the Geant4
secondaries of KEEP_ALL samples onto them). Every event is labelled by the detector its
interaction is in (SiTarget / SiPad / MTC). Per event:

  * tracking efficiency per charged truth particle (|pdg| != 15, p > PMIN GeV), per track
    collection and for any of them: a track matches the particle that holds > 50 % of its hit
    energy. Two denominators: "phys" (every such particle: the one a MOBO objective must use,
    so a layout that sees fewer particles is not rewarded) and "vis" (>= 3 measurements of its
    own: the algorithm's share). Fakes: tracks no particle holds > 50 % of; clones: matched
    tracks beyond the first per particle and collection;
  * a FUNNEL per particle, the first stage it fails:
      nohits    no measurement of its own;
      short     it ITSELF (not its secondaries) crossed fewer distinct layers in every detector
                than that detector's MinMeasPerSegment (job4: 8 SiTarget, 4 SiPad, 5 MTC): it
                interacted or ranged out too early for the tracker to be allowed to find it;
      unused    long enough, but none of its measurements is on any track;
      absorbed  its measurements are on tracks, all dominated by other particles;
      found     a track it dominates (with the fraction of its measurements that track holds);
  * a vertex from straight lines (first NFIT points per view after the vertex z) of
      oracle  every visible charged particle's OWN measurements: the detector's limit with
              perfect pattern recognition (truth decides which hits; their positions are the
              detector's). Points: SiTarget strips per view, SiPad pads and MTC U+V pairs
              (quality 3) in both views; MTC 1D stereo hits are not used;
      reco    every track (all collections, duplicate hit sets dropped), lines farther than
              RCUT[zone] mm from the fit removed one by one;
      reco_up the same lines, the most upstream point >= 2 of them meet at (upstream_vertex:
              not pulled downstream by secondary vertices);
      tracker the primary (type 1) of ACTSSequentialTracker's own SiTargetVertices, when the
              file has them (VertexFinding=True);
    against the true vertex, and -- with --pfa ShipPFA.root -- the PFA's cluster vertex;
  * prongs: the visible charged particles against the reco_up vertex's tracks.

    tracks_eval.py <out.json> <compact.xml> <tracks_seq.edm4hep.root> [--pfa ShipPFA.root]
    env: MAXEV (all), NFIT (3), RCUT ("1,10,10" mm: SiTarget, SiPad, MTC), PMIN (0.5 GeV)
"""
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
from inventory import truth_map, kind, NEUTRINOS, CHARGED_HADRONS  # noqa: E402

MAXEV = int(os.environ.get("MAXEV", "-1"))
NFIT = int(os.environ.get("NFIT", "3"))
RCUT = dict(zip(("SiTarget", "SiPad", "MTC"),
                (float(x) for x in os.environ.get("RCUT", "1,10,10").split(","))))
PMIN = float(os.environ.get("PMIN", "0.5"))
MIN_LAYERS = {0: 8, 1: 4, 2: 5}   # job4_tracking_seq.py MinMeasPerSegment
TRACKS = ("SiTargetTracks", "SiPadTracks", "MTCTracks", "GlobalTracks")
MEAS = ("SiTargetMeasurements", "SiPadMeasurements", "MTCSciFiMeasurements")
ZONES = ("SiTarget", "SiPad", "MTC")
PBINS = [0.5, 1, 2, 5, 1e9]


def points(h):
    """(view, z, u) of one measurement: view 0 measures x, 1 y."""
    p, t = h.getPosition(), h.getType()
    if t == 0:                                    # SiTarget strip: one view
        v = (h.getCellID() >> 20) & 1
        return [(v, p.z, p.x if v == 0 else p.y)]
    if t == 1 or (t == 2 and h.getQuality() == 3):   # SiPad pad, MTC U+V pair
        return [(0, p.z, p.x), (1, p.z, p.y)]
    return []                                     # MTC 1D stereo hit


def lines_of(hits, zmin=-1e9):
    """{view: (slope, intercept at z=0)} through the first NFIT points per view after zmin."""
    pts = {0: [], 1: []}
    for h in hits:
        for v, z, u in points(h):
            if z >= zmin:
                pts[v].append((z, u))
    out = {}
    for v, pp in pts.items():
        pp = sorted(pp)[:NFIT]
        if len(pp) >= 2 and pp[-1][0] - pp[0][0] > 1e-3:
            z, u = np.array(pp).T
            b, a = np.polyfit(z, u, 1)
            out[v] = (b, a)
    return out


def fit_vertex(lines):
    """Least squares (x, y, z) to a list of {view: (b, a)}: u_v = a + b z at the vertex."""
    rows, rhs = [], []
    for ln in lines:
        for v, (b, a) in ln.items():
            rows.append([1.0 if v == 0 else 0.0, 1.0 if v == 1 else 0.0, -b])
            rhs.append(a)
    if len(rows) < 3:
        return None
    A, y = np.array(rows), np.array(rhs)
    if np.linalg.matrix_rank(A) < 3:
        return None
    return np.linalg.lstsq(A, y, rcond=None)[0]


def dist(ln, vx):
    r = [(a + b * vx[2]) - vx[v] for v, (b, a) in ln.items()]
    return math.sqrt(sum(x * x for x in r))


def robust_vertex(lines, rcut):
    """Fit, then drop the worst line while it misses by more than rcut; >= 2 lines kept."""
    idx = list(range(len(lines)))
    while len(idx) >= 2:
        vx = fit_vertex([lines[i] for i in idx])
        if vx is None:
            return None, []
        d = [dist(lines[i], vx) for i in idx]
        k = int(np.argmax(d))
        if d[k] <= rcut:
            return vx, idx
        idx.pop(k)
    return None, []


def upstream_vertex(lines, z0s, rcut, gap=25.0):
    """The most upstream vertex at least two lines meet at: every pair's crossing within
    rcut of both, no more than `gap` mm in front of the pair's first hit (and not behind
    it), refit with every line within rcut that starts after it. Unlike robust_vertex it is
    not pulled downstream by secondary vertices (conversions, hadron interactions, decays)."""
    best = None
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            vx = fit_vertex([lines[i], lines[j]])
            if vx is None:
                continue
            zf = min(z0s[i], z0s[j])
            if not (zf - gap <= vx[2] <= zf + 1.0):
                continue
            if dist(lines[i], vx) > rcut or dist(lines[j], vx) > rcut:
                continue
            if best is not None and vx[2] >= best[0][2]:
                continue
            mem = [k for k in range(len(lines)) if z0s[k] >= vx[2] - 1.0 and dist(lines[k], vx) <= rcut]
            v2 = fit_vertex([lines[k] for k in mem])
            best = (v2 if v2 is not None else vx, mem)
    return best if best is not None else (None, [])


def category(nu, lep):
    if nu is None:
        return "?"
    f = abs(nu.getPDG())
    if lep is None:
        return "nc"
    if f != 16:
        return {14: "numu_cc", 12: "nue_cc"}.get(f, "?")
    d = [abs(x.getPDG()) for x in lep.getDaughters() if abs(x.getPDG()) not in NEUTRINOS]
    if not d:
        return "nutau_cc"
    if 13 in d:
        return "tau->mu"
    if 11 in d:
        return "tau->e"
    ch = sum(1 for x in d if x in CHARGED_HADRONS)
    return "tau->3h" if ch >= 3 else "tau->h"


def main():
    out, compact, path = sys.argv[1:4]
    pfa = sys.argv[sys.argv.index("--pfa") + 1] if "--pfa" in sys.argv else None
    from parse_geometry import SNDGeometry
    c = SNDGeometry(compact).constants
    z_si_start = c["SiTarget_z_position"] - c["SiTarget_dim_z"] / 2
    z_si_end = c["SiTarget_z_position"] + c["SiTarget_dim_z"] / 2
    z_pad_end = c["SiPad_z_position"] + c["SiPad_dim_z"] / 2
    clu_vtx = {}
    if pfa:
        import ROOT
        d = ROOT.RDataFrame("EventPFA", pfa).AsNumpy(["window_id", "vtx_source", "vtx_reco_x",
                                                      "vtx_reco_y", "vtx_reco_z"])
        for i, w in enumerate(d["window_id"]):
            if d["vtx_source"][i] > 0:
                clu_vtx[int(w)] = (d["vtx_reco_x"][i], d["vtx_reco_y"][i], d["vtx_reco_z"][i])

    parts, events = [], []
    tstat = {cn: {"tracks": 0, "fake": 0, "clone": 0} for cn in TRACKS}
    for iev, f in enumerate(Reader(path).get("events")):
        if iev == MAXEV:
            break
        tj = TruthJoin(f)
        mcs = tj.mcs
        if mcs is None or len(mcs) == 0:
            continue
        truth_of = truth_map(mcs)
        prim = [p for p in mcs if p.getGeneratorStatus() == 1]
        v = prim[0].getVertex()
        vtx = np.array([v.x, v.y, v.z])
        zone = ("SiTarget" if z_si_start <= vtx[2] <= z_si_end else "upstream" if vtx[2] < z_si_start
                else "SiPad" if vtx[2] <= z_pad_end else "MTC")
        cat = category(tj.neutrino(), tj.primary_lepton())

        # Measurements per particle: its own deposits (raw index, for the oracle) and, folded
        # (with its secondaries), the cells and layers it lit per detector.
        own, cells, layers = {}, {}, {}
        for cn in MEAS:
            for h in f.get(cn):
                d = tj.cell_truth(h.getCellID())
                if not d:
                    continue
                raw = max(d, key=d.get)
                own.setdefault(raw, []).append(h)
                t = truth_of(raw)
                cells.setdefault(t, set()).add(h.getCellID())
                # Layers the particle ITSELF crossed (not its secondaries: a hadron that
                # showers in the first iron slab lights many layers but leaves no track).
                if raw == t:
                    layers.setdefault(t, {}).setdefault(h.getType(), set()).add(round(h.getPosition().z, 1))

        # Tracks -> truth particle; which particles own the tracks a cell is on.
        matched = {cn: {} for cn in TRACKS}
        best_frac = {}
        owners_of_cell = {}
        reco_lines, reco_z0, seen = [], [], set()
        for cn in TRACKS:
            for trk in f.get(cn):
                hits = list(trk.getTrackerHits())
                acc = {}
                for h in hits:
                    for idx, e in tj.cell_truth(h.getCellID()).items():
                        t = truth_of(idx)
                        acc[t] = acc.get(t, 0.0) + e
                tstat[cn]["tracks"] += 1
                t = max(acc, key=acc.get) if acc else -1
                if t < 0 or acc[t] <= 0.5 * sum(acc.values()):
                    tstat[cn]["fake"] += 1
                    t = -1
                else:
                    matched[cn][t] = matched[cn].get(t, 0) + 1
                    if matched[cn][t] > 1:
                        tstat[cn]["clone"] += 1
                    mine = sum(1 for h in hits if h.getCellID() in cells.get(t, ()))
                    best_frac[t] = max(best_frac.get(t, 0.0), mine / max(1, len(cells.get(t, ()))))
                for h in hits:
                    owners_of_cell.setdefault(h.getCellID(), set()).add(t)
                key = frozenset(h.getCellID() for h in hits)
                if key and key not in seen:
                    seen.add(key)
                    ln = lines_of(hits)
                    if ln:
                        reco_lines.append(ln)
                        reco_z0.append(min(z for h in hits for _, z, _ in points(h)))

        # Truth charged particles.
        cand = sorted({truth_of(i) for i in range(len(mcs)) if mcs[i].getGeneratorStatus() == 1
                       or (len(mcs[i].getParents()) and abs(mcs[i].getParents()[0].getPDG()) == 15)})
        oracle_lines, n_vis_charged = [], 0
        for t in cand:
            p = mcs[t]
            a = abs(p.getPDG())
            if a in NEUTRINOS or a == 15 or p.getCharge() == 0:
                continue
            m = p.getMomentum()
            pm = math.sqrt(m.x ** 2 + m.y ** 2 + m.z ** 2)
            if pm < PMIN:
                continue
            role = "tau" if len(p.getParents()) and abs(p.getParents()[0].getPDG()) == 15 else "primary"
            mycells = cells.get(t, set())
            vis = len(mycells) >= 3
            n_vis_charged += vis
            rec = {cn: t in matched[cn] for cn in TRACKS}
            found = any(rec.values())
            nlay = {det: len(zs) for det, zs in layers.get(t, {}).items()}
            absorber = None
            if found:
                stage = "found"
            elif not mycells:
                stage = "nohits"
            elif all(n < MIN_LAYERS[det] for det, n in nlay.items()):   # also: no own layer at all
                stage = "short"
            else:
                on = {}
                for cid in mycells:
                    for o in owners_of_cell.get(cid, ()):
                        on[o] = on.get(o, 0) + 1
                stage = "unused" if not on else "absorbed"
                if on:   # who took most of its measurements: a fake track, the muon, ...
                    o = max(on, key=on.get)
                    absorber = "fake" if o < 0 else kind(mcs[o].getPDG())
            parts.append(dict(cat=cat, zone=zone, pdg=int(p.getPDG()), kind=kind(p.getPDG()), role=role,
                              p=pm, vis=bool(vis), any=found, stage=stage, absorber=absorber,
                              frac=best_frac.get(t), layers={str(k): n for k, n in nlay.items()}, **rec))
            ln = lines_of(own.get(t, []), vtx[2])
            if len(ln) == 2:
                oracle_lines.append(ln)

        rc = RCUT.get(zone, RCUT["SiTarget"])
        ev = dict(cat=cat, zone=zone, n_charged=n_vis_charged, n_reco_lines=len(reco_lines))
        vo, _ = robust_vertex(oracle_lines, rc)
        ev["oracle"] = (vo - vtx).tolist() if vo is not None else None
        vr, ir = robust_vertex(reco_lines, rc)
        ev["reco"] = (vr - vtx).tolist() if vr is not None else None
        ev["n_prongs_reco"] = len(ir)
        vu, iu = upstream_vertex(reco_lines, reco_z0, rc)
        ev["reco_up"] = (vu - vtx).tolist() if vu is not None else None
        ev["n_prongs_up"] = len(iu)
        if "SiTargetVertices" in f.getAvailableCollections():
            pv = [v for v in f.get("SiTargetVertices") if v.getType() == 1]
            if pv:
                q = pv[0].getPosition()
                ev["tracker"] = (np.array([q.x, q.y, q.z]) - vtx).tolist()
                ev["n_prongs_tracker"] = len(pv[0].getParameters()) // 2
        if iev in clu_vtx:
            ev["clusters"] = (np.array(clu_vtx[iev]) - vtx).tolist()
        events.append(ev)

    json.dump(dict(parts=parts, events=events, tracks=tstat,
                   config=dict(NFIT=NFIT, RCUT=RCUT, PMIN=PMIN, MIN_LAYERS=MIN_LAYERS)), open(out, "w"))
    report(parts, events, tstat)


def s68(x):
    if len(x) < 3:
        return float("nan")
    lo, hi = np.quantile(x, [0.16, 0.84])
    return 0.5 * (hi - lo)


def report(parts, events, tstat):
    print(f"events {len(events)}, charged truth particles (p > {PMIN} GeV) {len(parts)}")
    print("vertex zone: " + ", ".join(f"{z} {np.mean([e['zone'] == z for e in events]):.2f}"
                                      for z in ("upstream",) + ZONES))
    print("\ntrack collections: tracks, fake fraction, clone fraction")
    for cn, s in tstat.items():
        n = max(1, s["tracks"])
        print(f"  {cn:15s} {s['tracks']:7d}  fake {s['fake'] / n:.3f}  clone {s['clone'] / n:.3f}")

    print("\nefficiency (phys = every charged particle; vis = >= 3 own measurements)")
    print(f"  {'zone':9s} {'role':8s} {'kind':15s} {'n':>6s} {'vis':>5s} "
          + " ".join(f"{c[:8]:>8s}" for c in TRACKS) + f" {'any':>6s} {'any|vis':>8s}")
    for zone in ("all",) + ZONES:
        for role in ("primary", "tau"):
            for k in ("mu", "charged_hadron", "em"):
                s = [p for p in parts if p["role"] == role and p["kind"] == k and zone in ("all", p["zone"])]
                if len(s) < 10:
                    continue
                sv = [p for p in s if p["vis"]]
                print(f"  {zone:9s} {role:8s} {k:15s} {len(s):6d} {np.mean([p['vis'] for p in s]):5.2f} "
                      + " ".join(f"{np.mean([p[c] for p in s]):8.3f}" for c in TRACKS)
                      + f" {np.mean([p['any'] for p in s]):6.3f} "
                      + (f"{np.mean([p['any'] for p in sv]):8.3f}" if sv else "       -"))

    stages = ("nohits", "short", "unused", "absorbed", "found")
    print("\nfunnel (first stage failed), charged hadrons, primary + tau daughters; frac = share of "
          "its measurements on its best track")
    print(f"  {'zone':9s} {'p [GeV]':>10s} {'n':>6s} " + " ".join(f"{s:>9s}" for s in stages) + f" {'frac':>6s}")
    for zone in ("all",) + ZONES:
        for lo, hi in [(PBINS[0], 1e9)] + list(zip(PBINS[:-1], PBINS[1:])):
            s = [p for p in parts if p["kind"] == "charged_hadron" and zone in ("all", p["zone"])
                 and lo <= p["p"] < hi]
            if len(s) < 10:
                continue
            fr = [p["frac"] for p in s if p["frac"] is not None]
            lab = f"{lo:g}-{hi:g}" if hi < 1e8 else f">{lo:g}"
            print(f"  {zone:9s} {lab:>10s} {len(s):6d} "
                  + " ".join(f"{np.mean([p['stage'] == st for p in s]):9.3f}" for st in stages)
                  + (f" {np.median(fr):6.2f}" if fr else "      -"))
    print("  absorbed charged hadrons, by what took most of their measurements:")
    for zone in ("all",) + ZONES:
        s = [p for p in parts if p["kind"] == "charged_hadron" and p["stage"] == "absorbed"
             and zone in ("all", p["zone"])]
        if s:
            print(f"    {zone:9s} n={len(s):5d}  " + "  ".join(
                f"{a} {np.mean([p['absorber'] == a for p in s]):.2f}"
                for a in ("fake", "mu", "charged_hadron", "em", "neutral_hadron")))
    for k in ("mu",):
        s = [p for p in parts if p["kind"] == k]
        if s:
            print(f"  muons     {'all':>10s} {len(s):6d} "
                  + " ".join(f"{np.mean([p['stage'] == st for p in s]):9.3f}" for st in stages))

    print("\nvertex - true vertex [mm]: found fraction; median / s68 of dz; s68 of dx, dy; |dz| < 1 mm, < 5 mm")
    cats = sorted({e["cat"] for e in events})
    groups = [(z, lambda e, z=z: e["zone"] == z) for z in ZONES]
    groups += [(f"{c} | {z}", lambda e, c=c, z=z: e["cat"] == c and e["zone"] == z) for c in cats for z in ZONES]
    for name, sel in groups:
        E = [e for e in events if sel(e)]
        if len(E) < 10:
            continue
        print(f"  {name} (n={len(E)}, mean visible charged {np.mean([e['n_charged'] for e in E]):.1f})")
        for key in ("oracle", "reco", "reco_up", "tracker", "clusters"):
            d = np.array([e[key] for e in E if e.get(key) is not None])
            if len(d) < 3:
                continue
            print(f"    {key:9s} found {len(d) / len(E):.2f}  dz {np.median(d[:, 2]):7.2f} / {s68(d[:, 2]):7.2f}"
                  f"  dx {s68(d[:, 0]):6.2f}  dy {s68(d[:, 1]):6.2f}  |dz|<1 {np.mean(np.abs(d[:, 2]) < 1):.2f}"
                  f"  <5 {np.mean(np.abs(d[:, 2]) < 5):.2f}")

    print("\nprongs: visible charged particles vs reco-vertex tracks (reco vertex found)")
    for c in cats:
        for z in ZONES:
            E = [e for e in events if e["cat"] == c and e["zone"] == z and e.get("reco_up") is not None]
            if len(E) < 10:
                continue
            nt = np.array([e["n_charged"] for e in E]); nr = np.array([e["n_prongs_up"] for e in E])
            print(f"  {c:10s} {z:9s} n={len(E):5d}  true {nt.mean():.2f}  reco {nr.mean():.2f}  "
                  f"equal {np.mean(nt == nr):.2f}  reco<true {np.mean(nr < nt):.2f}")


if __name__ == "__main__":
    main()
