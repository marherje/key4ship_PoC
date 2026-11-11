"""Shower direction and missing p_T per clustering configuration, from job7's EventPFA.

The two physics quantities a nu_tau selection leans on (shower direction, missing p_T)
and the vertex, measured as ML-free resolutions so they can be MOBO objectives on any
geometry. The shower is everything visible but the muon (in nu_tau CC with tau -> mu
the tau's muon is the muon); PFASummaryWriter.cpp documents the estimators:
  hits       every hit, reco vertex (no clustering)
  hits_tv    every hit, true vertex
  hitsmc_tv  every hit the true muon does not dominate, true vertex (ceiling)
  clu        hits of the 3D clusters, reco vertex
  clu_tv     hits of the 3D clusters, true vertex
  pfo        SNDPFOBuilder's hadronic PFO direction
Per category (nu_mu CC, nu_e CC, NC, nu_tau CC by decay channel) and configuration:
  eff        fraction of events where the estimator is defined
  dth_q68    68 % quantile of the 3D angle to the true shower [mrad], PAIRED: on the
             events where every configuration defines that estimator
  ptmiss     sigma68 and median of ptmiss_reco - ptmiss_true [GeV] (events with a muon
             candidate that is the true muon, or no true muon), paired likewise
  vtx        sigma68 of vtx_reco_z - vtx_true_z [mm]
The first configuration is the reference: d_q68 is the paired difference to it, with
its 68 % bootstrap interval.

Usage: shower_dir_eval.py label=ShipPFA.root[,more samples] [...] [--json out.json]
       [--enu-min 10] [--fid 150]   (E_nu [GeV]; |x|,|y| of the true vertex [mm])
       [--zrange lo,hi]              (true vertex z window [mm], e.g. the SiTarget's)
"""
import json
import sys

import numpy as np
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
EST = ["hits", "hits_tv", "hitsmc_tv", "clu", "clu_tv", "pfo"]
TAU = {1: "tau->mu", 2: "tau->e", 3: "tau->h", 4: "tau->3h"}
TD = ["td_found", "td_nclu", "td_dtheta_mrad", "td_purity", "td_compl", "td_E_true", "td_sep_mrad"]
SEP_BINS = [0, 50, 150, 400, 1e9]   # true daughter <-> rest-of-shower angle [mrad]


def opt(name, default):
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


def read(paths):
    """Comma-separated files of one configuration (several samples): window_id is offset by
    1e7 per file so events of different samples never pair up."""
    out = {}
    for n, path in enumerate(paths.split(",")):
        cols = (["window_id", "flavour_true", "is_cc", "tau_decay", "muon_matched", "n_muon_cand",
                 "vtx_source", "E_nu_true", "vtx_true_x", "vtx_true_y", "vtx_true_z", "vtx_reco_z",
                 "p_mu_true", "ptmiss_true", "ptmiss_hits", "ptmiss_clu"]
                + [f"shw_{e}_dtheta_mrad" for e in EST])
        df = ROOT.RDataFrame("EventPFA", path)
        cols += [c for c in TD if df.HasColumn(c)]   # files before the tau-daughter columns
        d = {k: np.asarray(v, dtype=float) for k, v in df.AsNumpy(cols).items()}
        d["window_id"] = d["window_id"] + 1e7 * n
        for k, v in d.items():
            out[k] = np.concatenate([out[k], v]) if k in out else v
    return out


def category(d):
    f, cc, td = np.abs(d["flavour_true"]), d["is_cc"] > 0, d["tau_decay"].astype(int)
    cat = np.full(len(f), "", dtype=object)
    cat[(f == 14) & cc] = "numu_cc"
    cat[(f == 12) & cc] = "nue_cc"
    cat[~cc] = "nc"
    for k, n in TAU.items():
        cat[(f == 16) & cc & (td == k)] = n
    return cat


def q68(x):
    return float(np.quantile(x, 0.68)) if len(x) > 2 else float("nan")


def s68(x):
    if len(x) < 3:
        return float("nan")
    lo, hi = np.quantile(x, [0.16, 0.84])
    return float(0.5 * (hi - lo))


def boot(a, b, stat, n=400, seed=1):
    """68 % interval of stat(a) - stat(b) over paired resamples."""
    if len(a) < 10:
        return [float("nan")] * 2
    rng = np.random.default_rng(seed)
    ds = []
    for _ in range(n):
        i = rng.integers(0, len(a), len(a))
        ds.append(stat(a[i]) - stat(b[i]))
    return [float(v) for v in np.quantile(ds, [0.16, 0.84])]


def main():
    args = [a for a in sys.argv[1:] if "=" in a and not a.startswith("--")]
    jout = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
    enu_min, fid = opt("--enu-min", 0.0), opt("--fid", 1e9)
    labels, data = [], {}
    for a in args:
        lab, path = a.split("=", 1)
        labels.append(lab)
        d = read(path)
        data[lab] = {int(w): i for i, w in enumerate(d["window_id"])}, d
    # The events every configuration has, in the reference's order.
    common = sorted(set.intersection(*[set(m) for m, _ in data.values()]))
    rows = {lab: np.array([data[lab][0][w] for w in common], dtype=int) for lab in labels}
    ref = data[labels[0]][1]
    r0 = rows[labels[0]]
    cat = category({k: v[r0] for k, v in ref.items()})
    sel = ((ref["E_nu_true"][r0] > enu_min) & (np.abs(ref["vtx_true_x"][r0]) <= fid)
           & (np.abs(ref["vtx_true_y"][r0]) <= fid))
    if "--zrange" in sys.argv:   # true vertex z window [mm], e.g. the SiTarget
        zlo, zhi = (float(x) for x in sys.argv[sys.argv.index("--zrange") + 1].split(","))
        sel &= (ref["vtx_true_z"][r0] >= zlo) & (ref["vtx_true_z"][r0] <= zhi)
    col = {lab: (lambda name, lab=lab: data[lab][1][name][rows[lab]]) for lab in labels}

    out = {"events": len(common), "enu_min": enu_min, "fid_mm": fid, "categories": {}}
    for c in ["numu_cc", "nue_cc", "nc"] + list(TAU.values()):
        m = sel & (cat == c)
        if m.sum() == 0:
            continue
        res = {"n": int(m.sum()), "est": {}, "ptmiss": {}, "vtx": {}}
        for lab in labels:
            dz = col[lab]("vtx_reco_z")[m] - col[lab]("vtx_true_z")[m]
            ok = (col[lab]("vtx_source")[m] > 0) & np.isfinite(dz)
            res["vtx"][lab] = {"eff": float(ok.mean()), "dz_s68": s68(dz[ok]),
                               "dz_med": float(np.median(dz[ok])) if ok.any() else float("nan")}
        for e in EST:
            name = f"shw_{e}_dtheta_mrad"
            vals = {lab: col[lab](name)[m] for lab in labels}
            both = np.all([np.isfinite(v) for v in vals.values()], axis=0)
            res["est"][e] = {}
            for lab in labels:
                v = vals[lab]
                res["est"][e][lab] = {"eff": float(np.isfinite(v).mean()),
                                      "dth_q68": q68(v[both]), "n_paired": int(both.sum())}
                if lab != labels[0]:
                    res["est"][e][lab]["d_q68"] = q68(v[both]) - q68(vals[labels[0]][both])
                    res["est"][e][lab]["d_q68_ci"] = boot(v[both], vals[labels[0]][both], q68)
        # Missing p_T: a muon found and right, or no true muon at all.
        for e in ("hits", "clu"):
            d = {}
            for lab in labels:
                mu_ok = (col[lab]("muon_matched")[m] > 0) | (~np.isfinite(col[lab]("p_mu_true")[m])
                                                              & (col[lab]("n_muon_cand")[m] == 0))
                d[lab] = np.where(mu_ok, col[lab](f"ptmiss_{e}")[m] - col[lab]("ptmiss_true")[m], np.nan)
            both = np.all([np.isfinite(v) for v in d.values()], axis=0)
            res["ptmiss"][e] = {lab: {"eff": float(np.isfinite(d[lab]).mean()), "s68": s68(d[lab][both]),
                                      "median": float(np.median(d[lab][both])) if both.any() else float("nan"),
                                      "n_paired": int(both.sum())} for lab in labels}
            res["ptmiss"][e]["true_median"] = float(np.median(col[labels[0]]("ptmiss_true")[m]))
        # Muonless nu_tau: the tau's leading charged daughter as a cluster of its own,
        # in bins of its true angle to the rest of the shower.
        if c in ("tau->e", "tau->h", "tau->3h") and all("td_found" in data[lab][1] for lab in labels):
            res["td"] = {}
            sep = col[labels[0]]("td_sep_mrad")[m]
            for lo, hi in zip(SEP_BINS[:-1], SEP_BINS[1:]):
                b = (sep >= lo) & (sep < hi)
                if b.sum() == 0:
                    continue
                found = {lab: col[lab]("td_found")[m][b] > 0 for lab in labels}
                both = np.all(list(found.values()), axis=0)
                key = f"{lo:.0f}-{hi:.0f}" if hi < 1e8 else f">{lo:.0f}"
                res["td"][key] = {"n": int(b.sum()), "n_paired": int(both.sum())}
                for lab in labels:
                    g = lambda n: col[lab](n)[m][b]
                    f = found[lab]
                    res["td"][key][lab] = {
                        "found": float(f.mean()),
                        "nclu": float(g("td_nclu")[f].mean()) if f.any() else float("nan"),
                        "purity": float(np.nanmean(g("td_purity")[f])) if f.any() else float("nan"),
                        "compl": float(np.nanmean(g("td_compl")[f])) if f.any() else float("nan"),
                        "dth_q68": q68(g("td_dtheta_mrad")[both])}
        out["categories"][c] = res

    # A readable table.
    for c, res in out["categories"].items():
        print(f"\n== {c}  (n={res['n']})")
        print("  vertex dz s68 [mm]: " + "  ".join(
            f"{lab} {res['vtx'][lab]['dz_s68']:.1f} (eff {res['vtx'][lab]['eff']:.2f})" for lab in labels))
        print(f"  {'estimator':10s} " + " ".join(f"{lab:>22s}" for lab in labels) + "   [dth q68 mrad, paired; eff]")
        for e in EST:
            cells = []
            for lab in labels:
                v = res["est"][e][lab]
                dd = f" {v['d_q68']:+.0f}" if "d_q68" in v else ""
                cells.append(f"{v['dth_q68']:7.0f}{dd:>5s} ({v['eff']:.2f})")
            print(f"  {e:10s} " + " ".join(f"{s:>22s}" for s in cells) + f"   n={res['est'][e][labels[0]]['n_paired']}")
        for e in ("hits", "clu"):
            p = res["ptmiss"][e]
            print(f"  ptmiss_{e:4s} true median {p['true_median']:.2f} GeV; reco-true s68/median: " + "  ".join(
                f"{lab} {p[lab]['s68']:.2f}/{p[lab]['median']:+.2f}" for lab in labels) + f"  n={p[labels[0]]['n_paired']}")
        for key, t in res.get("td", {}).items():
            print(f"  tau daughter, sep {key:>8s} mrad (n={t['n']}, paired {t['n_paired']}): " + "  ".join(
                f"{lab} found {t[lab]['found']:.2f} nclu {t[lab]['nclu']:.1f} pur {t[lab]['purity']:.2f} "
                f"compl {t[lab]['compl']:.2f} dth {t[lab]['dth_q68']:.0f}" for lab in labels))
    if jout:
        json.dump(out, open(jout, "w"), indent=1)


if __name__ == "__main__":
    main()
