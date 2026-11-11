"""Figures and tables of the clustering paper (v3: truth, NuCLUE, k4CLUE, CyberCluster, ArborMod;
minimal digitization, SiPad 20 layers, guns 40 / 20 / 10 layers before the SiPad, beam prior on the
GENIE cluster direction). Style: paper_style.py (reds and blues, readable in black and white).

Inputs (launch_zone_reco.sh with RUN_TAG=r6, props_v3.json), under $SND_PFA_DATA/scratch/zones2:
  <geometry>/<A|B|C>/<gun>/r6/ShipPFA_<config>.root      particle guns
  base20/G/genie/r6/{ShipPFA,compare}_<config>.{root,json} GENIE, 2000 interactions
(RUN_TAG=r4 with props_round4.json for the round-4 configurations.)

Figures (PDF + PNG into $SND_PFA_DATA/plots/<RUN_TAG>, or argv[1]):
  fig_showers_<geometry>   per gun type and position: completeness and E_lead / E_true
  fig_scorecard            EM / hadronic / overall score per configuration, both geometries
  fig_clustering_summary   GENIE purity, completeness, F1
  fig_energy_ratio         GENIE E_reco / E_true (NC hadronic, nu_e CC)
  fig_electron_direction   GENIE electron-direction q68 by vertex detector (beam prior on)
and tables/round4.json with every number the paper quotes.
Error bars: 68 % bootstrap intervals over events (300 resamples) unless stated.
"""
import json, os, sys
import numpy as np
import ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT.gErrorIgnoreLevel = ROOT.kError
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../.."))
sys.path.insert(0, os.path.join(REPO, "simulation", "geometry"))
from parse_geometry import SNDGeometry

DATA = os.environ.get("SND_PFA_DATA", "/eos/experiment/ship/user/marquezh/snd_pfa")
Z = f"{DATA}/scratch/zones2"
TAG = os.environ.get("RUN_TAG", "r6")
GEN = f"{Z}/base20/G/genie/{TAG}"
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{DATA}/plots/{TAG}"
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(12345)
NBOOT = 300
TABLE = {}

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_style
paper_style.setup()
QUIET = paper_style.QUIET
ALGS = [(a[0], a[1], a[2], a[3], a[4]) for a in paper_style.ALGS]  # (label, config, colour, marker, filled)
LS = {a[1]: (a[5], a[6]) for a in paper_style.ALGS}                  # config -> (line style, width)
MAIN = [a[0] for a in ALGS]
GEOS = [("base20", "baseline (SiPad 20 layers, 1.0 X0 per SiTarget plane)"),
        ("t00184", "MOBO trial t00184 (2.3 X0 per SiTarget plane)")]
ZONES = [("A", "40 layers\nbefore SiPad"), ("B", "20 layers\nbefore SiPad"), ("C", "10 layers\nbefore SiPad")]
EM_GUNS = [("e-_5GeV", r"e$^-$ 5 GeV", 5.0), ("e-_20GeV", r"e$^-$ 20 GeV", 20.0),
           ("e-_5GeV_t30", r"e$^-$ 5 GeV, 30 mrad", 5.0), ("gamma_5GeV", r"$\gamma$ 5 GeV", 5.0)]
H_GUNS = [("pi+_10GeV", r"$\pi^+$ 10 GeV", 10.0), ("proton_1.5GeV", "p 1.5 GeV", 1.5)]


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}")
    plt.close(fig)
    print("wrote", f"{OUT}/{name}.pdf", flush=True)


def boot(fn, n, *arrays):
    """Statistic and its 68 % bootstrap interval (lower, upper distances)."""
    v = fn(*arrays)
    bs = []
    for _ in range(NBOOT):
        i = RNG.integers(0, n, n)
        bs.append(fn(*[a[i] for a in arrays]))
    lo, hi = np.nanquantile(bs, [0.16, 0.84])
    return float(v), float(v - lo), float(hi - v)


def q68(a):
    return float(np.quantile(a, 0.68)) if len(a) else np.nan


def sigma68(a):
    return float(0.5 * (np.quantile(a, 0.84) - np.quantile(a, 0.16))) if len(a) else np.nan


def mk(ax, x, v, lo, hi, a, label=None, ms=4.5, horizontal=False):
    lab, _, col, m, filled = a
    kw = dict(fmt=m, color=col, mfc=col if filled else "white", mec=col, ms=ms, capsize=1.8, lw=0.9, label=label)
    if horizontal:
        ax.errorbar(v, x, xerr=[[lo], [hi]], **kw)
    else:
        ax.errorbar(x, v, yerr=[[lo], [hi]], **kw)


# --------------------------------------------------------------------------- geometry
_geo = SNDGeometry(f"{Z}/base20/geometry.xml").constants
SI_END = _geo["SiTarget_z_position"] + _geo["SiTarget_dim_z"] / 2
MTC_FRONT = _geo["MTC40_z_position"] - _geo["MTC_total_length"] / 2
REGIONS = ["SiTarget", "SiPad", "MTC"]


def region(z):
    """Vertex detector from the true vertex z, with the baseline's detector boundaries."""
    return np.where(z < SI_END, 0, np.where(z < MTC_FRONT, 1, 2))


# --------------------------------------------------------------------------- guns
def gun_events(path):
    """Per event: completeness of the gun particle (its energy in its best cluster over all its
    clustered energy) and the leading-cluster energy."""
    Cl = ROOT.RDataFrame("Clusters3D", path).AsNumpy(["window_id", "energy", "mc_index", "mc_purity"])
    ev = {}
    for w, e, m, p in zip(Cl["window_id"], Cl["energy"], Cl["mc_index"], Cl["mc_purity"]):
        ev.setdefault(int(w), []).append((e, int(m), p))
    comp, lead = [], []
    for cl in ev.values():
        dom = {}
        for e, m, p in cl:
            dom[m] = dom.get(m, 0.0) + e * p
        g = max(dom, key=dom.get)
        own = [e * p for e, m, p in cl if m == g]
        comp.append(max(own) / sum(own))
        lead.append(max(e for e, _, _ in cl))
    return np.array(comp), np.array(lead)


_GUN = {}


def gun(geo, zone, g, cfg):
    k = (geo, zone, g, cfg)
    if k not in _GUN:
        p = f"{Z}/{geo}/{zone}/{g}/{TAG}/ShipPFA_{cfg}.root"
        _GUN[k] = gun_events(p) if os.path.exists(p) else None
    return _GUN[k]


def fig_showers(geo, gtitle):
    guns = EM_GUNS + H_GUNS
    algs = [a for a in ALGS if a[0] in MAIN]
    fig, axs = plt.subplots(len(guns), 2, figsize=(7.0, 1.55 * len(guns)), sharex=True)
    for gi, (g, gname, egun) in enumerate(guns):
        for j, a in enumerate(algs):
            for k, (zone, _) in enumerate(ZONES):
                r = gun(geo, zone, g, a[1])
                if r is None:
                    continue
                comp, lead = r
                xo = k + (j - (len(algs) - 1) / 2) * 0.11
                mk(axs[gi, 0], xo, *boot(np.mean, len(comp), comp), a, label=a[0] if gi == 0 and k == 0 else None, ms=4)
                rr = lead / egun
                mk(axs[gi, 1], xo, *boot(np.median, len(rr), rr), a, ms=4)
        axs[gi, 0].set_ylabel(f"{gname}\ncompleteness", fontsize=8)
        axs[gi, 1].set_ylabel(r"$E_\mathrm{lead}/E_\mathrm{true}$ (median)", fontsize=8)
        axs[gi, 1].axhline(1.0, color=QUIET, lw=0.6, ls=":")
        if gi == len(EM_GUNS) - 1:
            for ax in axs[gi]:
                ax.axhline(ax.get_ylim()[0], color=QUIET, lw=1.2)
    for ax in axs[-1]:
        ax.set_xticks(range(3), [z[1] for z in ZONES]); ax.set_xlim(-0.5, 2.5)
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="upper center", ncol=6, frameon=False,
               bbox_to_anchor=(0.5, 1.01), fontsize=7)
    fig.text(0.01, 0.0, f"Particle guns, {gtitle}; 500 events per point; top four rows "
             "electromagnetic, bottom two hadronic; 68 % bootstrap intervals",
             ha="left", va="bottom", fontsize=6.5, color=QUIET)
    fig.tight_layout(rect=(0, 0.01, 1, 0.97))
    save(fig, f"fig_showers_{geo}")


EXTRA_SCORES = []  # configurations scored but not drawn


def scores():
    """EM, hadronic and overall score per (configuration, geometry): the mean completeness
    over the guns of each class and the three positions, with a bootstrap over events."""
    out = {}
    for a in ALGS + [(c, c, "k", "o", True) for c in EXTRA_SCORES]:
        for geo, _ in GEOS:
            per = {"EM": [], "H": []}
            for cls, guns in (("EM", EM_GUNS), ("H", H_GUNS)):
                for g, _, _ in guns:
                    for zone, _ in ZONES:
                        r = gun(geo, zone, g, a[1])
                        if r is not None:
                            per[cls].append(r[0])
            if not per["EM"] or not per["H"]:
                continue
            res = {}
            for cls in ("EM", "H"):
                arrs = per[cls]
                fn = lambda *xs: float(np.mean([x.mean() for x in xs]))
                v = fn(*arrs)
                bs = [fn(*[x[RNG.integers(0, len(x), len(x))] for x in arrs]) for _ in range(NBOOT)]
                lo, hi = np.quantile(bs, [0.16, 0.84])
                res[cls] = (v, v - lo, hi - v)
            ov = 0.5 * (res["EM"][0] + res["H"][0])
            e = 0.5 * np.hypot(0.5 * (res["EM"][1] + res["EM"][2]), 0.5 * (res["H"][1] + res["H"][2]))
            res["overall"] = (ov, e, e)
            out[(a[1], geo)] = res
    return out


def fig_scorecard(sc):
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 3.4), sharey=True)
    algs = [a for a in ALGS if any((a[1], g) in sc for g, _ in GEOS)]
    y = np.arange(len(algs))[::-1]
    for ax, cls, name in zip(axs, ("EM", "H", "overall"), ("EM showers", "Hadronic showers", "Average (EM + H) / 2")):
        for yi, a in zip(y, algs):
            for gi, (geo, _) in enumerate(GEOS):
                if (a[1], geo) not in sc:
                    continue
                v, lo, hi = sc[(a[1], geo)][cls]
                aa = (a[0], a[1], a[2], a[3], gi == 0)   # filled: baseline, open: t00184
                mk(ax, yi + (0.15 if gi == 0 else -0.15), v, lo, hi, aa, horizontal=True, ms=4.5)
        ax.set_xlabel(f"{name}\nmean completeness")
        ax.set_title(name, fontsize=8.5)
    axs[0].set_yticks(y, [a[0] for a in algs])
    axs[0].set_ylim(-0.6, len(algs) - 0.4)
    from matplotlib.lines import Line2D
    axs[2].legend([Line2D([], [], marker="o", ls="", color=QUIET, mfc=QUIET),
                   Line2D([], [], marker="o", ls="", color=QUIET, mfc="white")],
                  ["baseline", "t00184"], frameon=False, fontsize=7, loc="lower left")
    fig.text(0.01, -0.02, "Filled (upper): baseline; open (lower): t00184. EM: e$^-$ 5, 20 GeV, "
             "e$^-$ 5 GeV at 30 mrad, $\\gamma$ 5 GeV; hadronic: $\\pi^+$ 10 GeV, p 1.5 GeV; each at "
             "40, 20 and 10 layers before the SiPad. 68 % bootstrap intervals.", fontsize=6.5,
             color=QUIET, ha="left", va="top", wrap=True)
    fig.tight_layout()
    save(fig, "fig_scorecard")


# --------------------------------------------------------------------------- GENIE
def compare(cfg):
    p = f"{GEN}/compare_{cfg}.json"
    return json.load(open(p))[cfg] if os.path.exists(p) else None


def fig_clustering_summary():
    rows = []
    for a in ALGS:
        c = compare(a[1])
        if c is None:
            continue
        pn = np.array([x["pur_num"] for x in c]); pd = np.array([x["pur_den"] for x in c])
        cn = np.array([x["comp_num"] for x in c]); cd = np.array([x["comp_den"] for x in c])
        un = np.array([x["E_uncl"] for x in c])
        pur = lambda a_, b_: a_.sum() / b_.sum()
        f1 = lambda a_, b_, c_, d_: 2 * pur(a_, b_) * pur(c_, d_) / (pur(a_, b_) + pur(c_, d_))
        n = len(c)
        r = (a, boot(pur, n, pn, pd), boot(pur, n, cn, cd), boot(f1, n, pn, pd, cn, cd))
        rows.append(r)
        TABLE.setdefault("genie", {})[a[1]] = {
            "clusters": float(np.mean([x["n3d"] for x in c])), "purity": r[1], "completeness": r[2],
            "f1": r[3], "unclustered_GeV": float(un.sum())}
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 3.0), sharey=True)
    y = np.arange(len(rows))[::-1]
    for ax, k, name in zip(axs, (1, 2, 3), ("Purity", "Completeness", "F1")):
        for yi, r in zip(y, rows):
            mk(ax, yi, *r[k], r[0], horizontal=True, ms=5)
        ax.axvline(rows[0][k][0], color="black", ls=":", lw=0.8)
        ax.set_xlabel(name)
    axs[0].set_yticks(y, [r[0][0] for r in rows]); axs[0].set_ylim(-0.6, len(rows) - 0.4)
    fig.text(0.99, 0.0, "GENIE on the baseline, 2000 interactions; 68 % bootstrap intervals; dotted: truth clustering",
             ha="right", va="bottom", fontsize=6.5, color=QUIET)
    fig.tight_layout()
    save(fig, "fig_clustering_summary")


def fig_energy_ratio():
    sel = {"NC": "NC", "nue": "nue CC"}
    fig = plt.figure(figsize=(7.0, 4.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[2.2, 1.3], hspace=0.38, wspace=0.25)
    bins = np.linspace(0, 1.6, 33)
    for j, (key, qty, true, title) in enumerate((
            ("NC", "E_had", "ehad", r"NC: $E_\mathrm{had}^\mathrm{reco}/E_\mathrm{had}^\mathrm{true}$"),
            ("nue", "E_nu", "enu", r"$\nu_e$ CC: $E_\nu^\mathrm{reco}/E_\nu^\mathrm{true}$"))):
        ax = fig.add_subplot(gs[0, j]); bx = fig.add_subplot(gs[1, j])
        stats = []
        for a in ALGS:
            c = compare(a[1])
            if c is None:
                continue
            r = np.array([x[qty] / x[true] for x in c if x["klass"] == sel[key] and x[true] > 0])
            if a[0] in MAIN:
                h, e = np.histogram(np.clip(r, bins[0], bins[-1] - 1e-9), bins)
                w = 1.0 / (h.sum() * np.diff(e)); cen = 0.5 * (e[1:] + e[:-1])
                ax.stairs(h * w, e, color=a[2], lw=LS[a[1]][1], ls=LS[a[1]][0], label=a[0])
                ax.errorbar(cen, h * w, yerr=np.sqrt(h) * w, fmt="none", ecolor=a[2], lw=0.6)
            st = (a, boot(np.median, len(r), r), boot(sigma68, len(r), r))
            stats.append(st)
            TABLE.setdefault("energy_" + key, {})[a[1]] = {"median": st[1], "sigma68": st[2], "n": len(r)}
        ax.axvline(1.0, color=QUIET, lw=0.6, ls=":")
        ax.set_xlabel(title); ax.set_ylabel("Normalised events"); ax.set_xlim(bins[0], bins[-1])
        ax.legend(frameon=False, loc="upper left", fontsize=6.8)
        for xi, s in enumerate(stats):
            a = s[0]
            bx.errorbar(xi - 0.13, s[1][0], yerr=[[s[1][1]], [s[1][2]]], fmt=a[3], color=a[2], mfc=a[2], mec=a[2], ms=4, capsize=1.5, lw=0.9)
            bx.errorbar(xi + 0.13, s[2][0], yerr=[[s[2][1]], [s[2][2]]], fmt=a[3], color=a[2], mfc="white", mec=a[2], ms=4, capsize=1.5, lw=0.9)
        bx.axhline(1.0, color=QUIET, lw=0.6, ls=":")
        bx.set_xticks(range(len(stats)), [s[0][0].replace(" clustering", "") for s in stats], rotation=40, ha="right", fontsize=6.8)
        bx.set_ylabel("median (filled)\n" + r"$\sigma_{68}$ (open)", fontsize=8); bx.set_ylim(0, 1.2)
    fig.subplots_adjust(bottom=0.22)
    fig.text(0.01, 0.005, "GENIE on the baseline; errors: Poisson (histograms), 68 % bootstrap (median, $\\sigma_{68}$)",
             ha="left", va="bottom", fontsize=6.5, color=QUIET)
    save(fig, "fig_energy_ratio")


def electrons(cfg):
    """Per nu_e CC event: vertex z, the true electron angle to the beam and the direction error
    of the electron's leading cluster."""
    p = f"{GEN}/ShipPFA_{cfg}.root"
    if not os.path.exists(p):
        return None
    Cl = ROOT.RDataFrame("Clusters3D", p).AsNumpy(
        ["window_id", "energy", "mc_pdg", "is_primary_lepton", "mc_px", "mc_py", "mc_pz", "axis_x", "axis_y", "axis_z"])
    E = ROOT.RDataFrame("EventPFA", p).AsNumpy(["window_id", "flavour_true", "is_cc", "vtx_true_z"])
    nue = {int(w): z for w, f, c, z in zip(E["window_id"], E["flavour_true"], E["is_cc"], E["vtx_true_z"]) if abs(f) == 12 and c}
    best = {}
    for i, w in enumerate(Cl["window_id"]):
        w = int(w)
        if w in nue and Cl["is_primary_lepton"][i] and abs(Cl["mc_pdg"][i]) == 11:
            if w not in best or Cl["energy"][i] > Cl["energy"][best[w]]:
                best[w] = i
    w = np.array(sorted(best)); idx = np.array([best[k] for k in w], dtype=int)
    t = np.stack([Cl["mc_px"][idx] / Cl["mc_pz"][idx], Cl["mc_py"][idx] / Cl["mc_pz"][idx], np.ones(len(idx))], 1)
    az = Cl["axis_z"][idx]
    q = np.stack([np.where(az > 0, Cl["axis_x"][idx] / az, 0), np.where(az > 0, Cl["axis_y"][idx] / az, 0), np.ones(len(idx))], 1)
    cos = (t * q).sum(1) / np.linalg.norm(t, axis=1) / np.linalg.norm(q, axis=1)
    return {"w": w, "z": np.array([nue[k] for k in w]), "dtheta": 1e3 * np.arccos(np.clip(cos, -1, 1)),
            "theta": 1e3 * np.arccos(1 / np.linalg.norm(t, axis=1)), "n_nue": len(nue)}


def fig_electron_direction():
    base = electrons("truth")
    regs = ["All"] + REGIONS
    algs = [a for a in ALGS if a[0] in MAIN]
    fig, ax = plt.subplots(figsize=(7.0, 3.0))
    for k in range(len(regs)):
        m = np.ones(len(base["z"]), bool) if k == 0 else region(base["z"]) == k - 1
        v, lo, hi = boot(q68, m.sum(), base["theta"][m])
        ax.fill_between([k - 0.42, k + 0.42], v - lo, v + hi, color="#c6dbef", alpha=0.6, lw=0,
                        label="Beam axis (no measurement)" if k == 0 else None)
        TABLE.setdefault("edir", {}).setdefault("beam_axis", {})[regs[k]] = (v, lo, hi, int(m.sum()))
    for j, a in enumerate(algs):
        r = electrons(a[1])
        if r is None:
            continue
        for k in range(len(regs)):
            m = np.ones(len(r["z"]), bool) if k == 0 else region(r["z"]) == k - 1
            b = boot(q68, m.sum(), r["dtheta"][m])
            mk(ax, k + (j - (len(algs) - 1) / 2) * 0.1, *b, a, label=a[0] if k == 0 else None)
            TABLE.setdefault("edir", {}).setdefault(a[1], {})[regs[k]] = b + (int(m.sum()),)
        TABLE["edir"][a[1]]["found"] = len(r["w"]) / max(1, r["n_nue"])
    ax.set_xticks(range(len(regs)), [f"{g}\n(n={int((region(base['z']) == i - 1).sum()) if i else len(base['z'])})" for i, g in enumerate(regs)])
    ax.set_ylabel(r"$\delta\theta_e$ 68 % quantile [mrad]"); ax.set_ylim(0, None); ax.set_xlim(-0.5, len(regs) - 0.5)
    ax.legend(frameon=False, fontsize=6.5, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    fig.text(0.99, 0.0, r"GENIE on the baseline, $\nu_e$ CC by true vertex detector; beam prior 0.07 rad; 68 % bootstrap intervals",
             ha="right", va="bottom", fontsize=6.5, color=QUIET)
    fig.tight_layout()
    save(fig, "fig_electron_direction")


def paired(a, b, rng_n=1000):
    """Paired bootstrap of the q68 difference a - b over common nu_e CC events, by region."""
    A, B = electrons(a), electrons(b)
    if A is None or B is None:
        return None
    common = np.intersect1d(A["w"], B["w"])
    ia = np.searchsorted(A["w"], common); ib = np.searchsorted(B["w"], common)
    da, db, z = A["dtheta"][ia], B["dtheta"][ib], A["z"][ia]
    out = {}
    for k, name in enumerate(["All"] + REGIONS):
        m = np.ones(len(z), bool) if k == 0 else region(z) == k - 1
        x, y = da[m], db[m]
        if len(x) < 10:
            continue
        d0 = q68(x) - q68(y)
        bs = []
        for _ in range(rng_n):
            i = RNG.integers(0, len(x), len(x)); bs.append(q68(x[i]) - q68(y[i]))
        out[name] = (d0, float(np.quantile(bs, 0.16)), float(np.quantile(bs, 0.84)), float(np.mean(np.array(bs) >= 0)), len(x))
    return out


if __name__ == "__main__":
    which = os.environ.get("FIGS", "showers,scorecard,summary,energy,direction,stats").split(",")
    if "showers" in which:
        for g, t in GEOS: fig_showers(g, t)
    if "scorecard" in which:
        sc = scores()
        TABLE["scores"] = {f"{k[0]}|{k[1]}": v for k, v in sc.items()}
        fig_scorecard(sc)
    if "summary" in which: fig_clustering_summary()
    if "energy" in which: fig_energy_ratio()
    if "direction" in which: fig_electron_direction()
    if "stats" in which:
        TABLE["paired"] = {f"nuclue-{b}": paired("nuclue", b) for b in ("k4clue", "cyberclustermod", "arbor")}
    os.makedirs(f"{OUT}/tables", exist_ok=True)
    old = {}
    tp = f"{OUT}/tables/guns_genie.json"
    if os.path.exists(tp):
        old = json.load(open(tp))
    old.update(TABLE)
    json.dump(old, open(tp, "w"), indent=1, default=float)
    print("wrote", tp)
