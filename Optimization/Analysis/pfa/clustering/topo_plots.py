"""Figures and tables of the standardized-topology study (launch_topo_sims.sh, topo_eval.py).

Reads $SND_PFA_DATA/scratch/topo/<geometry>/<A|B|C>/<T>_<angle>/r5/topo_<config>.json and writes
into $SND_PFA_DATA/plots/<RUN_TAG> (or argv[1]):
  fig_topo_separation_<geo>   fraction of particles separated vs opening angle, one panel per topology
  fig_topo_f1                 per-particle F1 per topology (all angles and depths), both geometries
  fig_topo_types              separation by particle type vs angle (T2: e, pi, pi0; T3; T4; T7 by channel)
  fig_topo_summary            GENIE-weighted score per configuration, both geometries
  tables/topo.json            every number
Error bars: 68 % bootstrap intervals over events (200 resamples).
"""
import glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = os.environ.get("SND_PFA_DATA", "/eos/experiment/ship/user/marquezh/snd_pfa")
TOPO = f"{DATA}/scratch/topo"
TAG = os.environ.get("RUN_TAG", "r6")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{DATA}/plots/{TAG}"
os.makedirs(f"{OUT}/tables", exist_ok=True)
RNG = np.random.default_rng(7)
NB = 200
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paper_style import ALGS as CFG, QUIET, kw, setup
setup()
NC = len(CFG)
TOPOS = [("T1", r"T1  e$^-$ + $\pi^+$"), ("T2", r"T2  e$^-$ + jet"), ("T3", r"T3  $\mu^-$ + jet"),
         ("T4", "T4  hadronic jet (NC)"), ("T5", r"T5  $\pi^+$ + $\pi^+$"), ("T6", r"T6  e$^-$ + $\gamma$"),
         ("T7", r"T7  $\tau^-$ + jet")]
ANGLES = [50, 100, 250, 500]
ZONES = {"A": "40 planes before SiPad", "B": "20 planes before SiPad", "C": "10 planes before SiPad"}
GEOS = [("base20", "baseline"), ("t00184", "t00184 (2.3 X0 per plane)")]
# GENIE composition (baseline, 2000 interactions) and its lepton-hadron opening-angle spread
WEIGHT_T = {"T3": 0.52, "T1": 0.12, "T2": 0.12, "T4": 0.23, "T7": 0.015}
WEIGHT_A = {50: 0.10, 100: 0.20, 250: 0.40, 500: 0.30}
_cache = {}


def load(geo, zone, topo, ang, cfg):
    k = (geo, zone, topo, ang, cfg)
    if k not in _cache:
        p = f"{TOPO}/{geo}/{zone}/{topo}_{ang}/{TAG}/topo_{cfg}.json"
        _cache[k] = json.load(open(p))["events"] if os.path.exists(p) else None
    return _cache[k]


def boot(fn, rows):
    if not rows:
        return np.nan, 0.0, 0.0
    v = fn(rows)
    bs = [fn([rows[i] for i in RNG.integers(0, len(rows), len(rows))]) for _ in range(NB)]
    lo, hi = np.nanquantile(bs, [0.16, 0.84])
    return v, v - lo, hi - v


sepf = lambda rows: float(np.mean([r["sep_frac"] for r in rows]))


def f1(rows):
    pn = sum(r["pur_num"] for r in rows); pd = sum(r["pur_den"] for r in rows)
    cn = sum(r["comp_num"] for r in rows); cd = sum(r["comp_den"] for r in rows)
    p, c = pn / max(pd, 1e-9), cn / max(cd, 1e-9)
    return 2 * p * c / max(p + c, 1e-9)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}")
    plt.close(fig)
    print("wrote", f"{OUT}/{name}.pdf", flush=True)


TABLE = {}


def fig_separation(geo, gname, zone="B"):
    fig, axs = plt.subplots(2, 4, figsize=(7.2, 4.0), sharex=True, sharey=True)
    for ax, (t, tname) in zip(axs.flat, TOPOS):
        for j, alg in enumerate(CFG):
            lab, cfg = alg[:2]
            if t == "T7" and cfg == "truth":
                continue  # T7 keeps every particle: truth by primary is not a reference there
            ys = [boot(sepf, load(geo, zone, t, a, cfg) or []) for a in ANGLES]
            x = np.array(ANGLES) * (1 + 0.04 * (j - (NC - 1) / 2))
            ax.errorbar(x, [y[0] for y in ys], yerr=[[y[1] for y in ys], [y[2] for y in ys]], label=lab,
                        **kw(alg, ms=3.4))
            TABLE.setdefault("separation", {}).setdefault(geo, {}).setdefault(t, {})[cfg] = [y[0] for y in ys]
        ax.set_xscale("log"); ax.set_xticks(ANGLES, [str(a) for a in ANGLES]); ax.minorticks_off(); ax.set_xlim(38, 660)
        ax.set_title(tname, fontsize=8); ax.set_ylim(-0.03, 1.05)
    axs.flat[-1].axis("off")
    axs.flat[-1].legend(*axs.flat[0].get_legend_handles_labels(), loc="center", frameon=False, fontsize=7)
    for ax in axs[1]:
        ax.set_xlabel("opening angle [mrad]")
    for ax in axs[:, 0]:
        ax.set_ylabel("particles separated")
    fig.text(0.01, -0.01, f"{gname}; vertex {ZONES[zone]}; 500 events per point; a particle is separated when it "
             "dominates its best cluster with > 50 % of its energy (pi0: dominates); 68 % bootstrap intervals; T7 without truth clustering (not a valid reference there)",
             fontsize=6.3, color=QUIET)
    fig.tight_layout()
    save(fig, f"fig_topo_separation_{geo}")


def fig_f1():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for ax, (geo, gname) in zip(axs, GEOS):
        for j, alg in enumerate(CFG):
            lab, cfg = alg[:2]
            vals = []
            for k, (t, _) in enumerate(TOPOS):
                rows = [] if (t, cfg) == ("T7", "truth") else \
                    [r for z in "ABC" for a in ANGLES for r in (load(geo, z, t, a, cfg) or [])]
                vals.append(boot(f1, rows))
            ax.errorbar(np.arange(len(TOPOS)) + (j - (NC - 1) / 2) * 0.13, [v[0] for v in vals],
                        yerr=[[v[1] for v in vals], [v[2] for v in vals]], label=lab, **kw(alg, line=False, ms=4))
            TABLE.setdefault("f1", {}).setdefault(geo, {})[cfg] = [v[0] for v in vals]
        ax.set_xticks(range(len(TOPOS)), [t for t, _ in TOPOS]); ax.set_title(gname, fontsize=8.5)
    axs[0].set_ylabel("per-particle F1 (all angles and depths)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=len(CFG), frameon=False,
               bbox_to_anchor=(0.5, 1.06), fontsize=7)
    fig.tight_layout()
    save(fig, "fig_topo_f1")


def fig_types(geo="base20", zone="B"):
    panels = [("T2", "e"), ("T2", "pi"), ("T2", "pi0"), ("T3", "pi"), ("T4", "pi"), ("T4", "p"),
              ("T7", "tau-products")]
    fig, axs = plt.subplots(2, 4, figsize=(7.2, 4.0), sharex=True, sharey=True)
    for ax, (t, typ) in zip(axs.flat, panels):
        for j, alg in enumerate(CFG):
            lab, cfg = alg[:2]
            ys = []
            for a in ANGLES:
                rows = load(geo, zone, t, a, cfg) or []
                if typ == "tau-products":
                    fn = lambda rs: float(np.mean([np.mean([x for k, v in r["sep_by"].items()
                                                            if k not in ("pi", "pi0", "p") for x in v] or [0])
                                                   for r in rs]))
                else:
                    rows = [r for r in rows if typ in r["sep_by"]]
                    fn = lambda rs, ty=typ: float(np.mean([np.mean(r["sep_by"][ty]) for r in rs]))
                ys.append(boot(fn, rows))
            x = np.array(ANGLES) * (1 + 0.04 * (j - (NC - 1) / 2))
            ax.errorbar(x, [y[0] for y in ys], yerr=[[y[1] for y in ys], [y[2] for y in ys]], label=lab,
                        **kw(alg, ms=3.4))
        ax.set_xscale("log"); ax.set_xticks(ANGLES, [str(a) for a in ANGLES]); ax.minorticks_off(); ax.set_xlim(38, 660)
        ax.set_title(f"{t}: {typ}", fontsize=8); ax.set_ylim(-0.03, 1.05)
    axs.flat[-1].axis("off")
    axs.flat[-1].legend(*axs.flat[0].get_legend_handles_labels(), loc="center", frameon=False, fontsize=7)
    for ax in axs[1]:
        ax.set_xlabel("opening angle [mrad]")
    for ax in axs[:, 0]:
        ax.set_ylabel("separated")
    fig.text(0.01, -0.01, "Baseline, vertex 20 planes before the SiPad. T7: the tau's visible decay products "
             "(leptonic and hadronic decays together).", fontsize=6.3, color=QUIET)
    fig.tight_layout()
    save(fig, "fig_topo_types")


def weighted(geo, cfg, metric):
    """GENIE-weighted score: topologies by GENIE's class composition, angles by its spread."""
    num = den = 0.0
    for t, wt in WEIGHT_T.items():
        for a, wa in WEIGHT_A.items():
            rows = [r for z in "ABC" for r in (load(geo, z, t, a, cfg) or [])]
            if rows:
                num += wt * wa * metric(rows); den += wt * wa
    return num / den if den else np.nan


def fig_summary():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True)
    y = np.arange(len(CFG))[::-1]
    for ax, (name, metric) in zip(axs, (("particles separated", sepf), ("per-particle F1", f1))):
        for yi, alg in zip(y, CFG):
            lab, cfg, col, mk = alg[:4]
            for gi, (geo, _) in enumerate(GEOS):
                v = weighted(geo, cfg, metric)
                TABLE.setdefault("weighted", {}).setdefault(name, {}).setdefault(cfg, {})[geo] = v
                ax.plot(v, yi + (0.12 if gi == 0 else -0.12), mk, color=col, mfc=col if gi == 0 else "white",
                        mec=col, ms=5)
        ax.set_xlabel(f"GENIE-weighted {name}")
    axs[0].set_yticks(y, [c[0] for c in CFG])
    fig.text(0.01, -0.02, "Topologies weighted by GENIE's composition (T3 52 %, T1+T2 24 %, T4 23 %, T7 1.5 %), angles "
             "by its lepton-hadron spread (50/100/250/500 mrad: 10/20/40/30 %), all depths. Filled: baseline; "
             "open: t00184.", fontsize=6.3, color=QUIET)
    fig.tight_layout()
    save(fig, "fig_topo_summary")


if __name__ == "__main__":
    for g, n in GEOS:
        fig_separation(g, n)
    fig_f1()
    fig_types()
    fig_summary()
    json.dump(TABLE, open(f"{OUT}/tables/topo.json", "w"), indent=1, default=float)
    print("wrote", f"{OUT}/tables/topo.json")
