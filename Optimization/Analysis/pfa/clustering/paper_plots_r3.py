"""Figures of the clustering paper, ROUND 3 (kept for reproducibility; round 4: paper_plots.py).

  * fig_clustering_summary   purity, completeness, F1 per algorithm (GENIE, exact cone_compare)
  * fig_energy_ratio         E_reco / E_true distributions (NC hadronic, nu_e CC) + median, sigma68
  * fig_electron_direction   q68 of the electron-direction error by vertex detector, without and
                             with the beam prior, against the beam-axis baseline
  * fig_prior_bias           direction error vs the true electron angle, without and with the prior
  * fig_zones_<geometry>     guns in zones A / B / C: completeness and E_lead / E_true per algorithm

Every error bar is a 68 % bootstrap interval over events (300 resamples) unless stated.
Usage: paper_plots.py [outdir]   (default $SND_PFA_DATA/plots/round3)
"""
import json, os, sys
import numpy as np
import ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT.gErrorIgnoreLevel = ROOT.kError
DATA = os.environ.get("SND_PFA_DATA", "/eos/experiment/ship/user/marquezh/snd_pfa")
SCAN = f"{DATA}/scratch/scan3"
ZONES = f"{DATA}/scratch/zones"
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{DATA}/plots/round3"
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(12345)
NBOOT = 300

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.8,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "axes.grid": False, "savefig.bbox": "tight", "savefig.dpi": 200, "pdf.fonttype": 42,
})
# Fixed categorical order (validated reference palette); truth = black, never a hue.
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
ALGS = [  # (label, scan3 tag, zone tag, colour, marker)
    ("Truth clustering", "truth", "truth", "black", "s"),
    ("NuCLUE", "nuclue_default", "nuclue", C[0], "o"),
    ("CLUEMod", "cluemod_f2", "cluemod", C[1], "D"),
    ("k4CLUE", "k4clue_dc2_rc0.04", "k4clue", C[2], "^"),
    ("CyberCluster", "cyber_r3_a0.6", "cybercluster", C[3], "v"),
    ("CyberClusterMod", "cybermod_r3_a0.6", "cyberclustermod", C[4], "<"),
    ("Arbor", "arbor_w2_r1.5", "arbor", C[5], ">"),
    ("ArborHits", "arborhits_w2_r1", "arborhits", C[6], "P"),
]
MAIN = ["Truth clustering", "NuCLUE", "CLUEMod", "k4CLUE", "CyberCluster"]


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}")
    plt.close(fig)
    print("wrote", f"{OUT}/{name}.pdf")


def boot(fn, n, *arrays):
    """Statistic fn(*arrays) and its 68 % bootstrap interval over the n events."""
    v = fn(*arrays)
    bs = []
    for _ in range(NBOOT):
        i = RNG.integers(0, n, n)
        bs.append(fn(*[a[i] for a in arrays]))
    lo, hi = np.nanquantile(bs, [0.16, 0.84])
    return v, v - lo, hi - v


def q68(a):
    return float(np.quantile(a, 0.68)) if len(a) else np.nan


def sigma68(a):
    return float(0.5 * (np.quantile(a, 0.84) - np.quantile(a, 0.16))) if len(a) else np.nan


def region(z):
    """Vertex detector from the true vertex z (baseline layout of GENIE ref_a)."""
    return np.where(z < -200, 0, np.where(z < 0, 1, 2))


REGIONS = ["SiTarget", "SiPad", "MTC"]


def events(tag):
    p = f"{SCAN}/{tag}/ShipPFA_genie.root"
    return ROOT.RDataFrame("EventPFA", p).AsNumpy(
        ["flavour_true", "is_cc", "vtx_true_z", "e_cluster_found", "e_dtheta_mrad"])


def electrons(tag):
    """Per nu_e CC event: true and reconstructed slopes of the electron's leading cluster."""
    p = f"{SCAN}/{tag}/ShipPFA_genie.root"
    Cl = ROOT.RDataFrame("Clusters3D", p).AsNumpy(
        ["window_id", "energy", "mc_pdg", "is_primary_lepton", "mc_px", "mc_py", "mc_pz",
         "axis_x", "axis_y", "axis_z"])
    E = ROOT.RDataFrame("EventPFA", p).AsNumpy(["window_id", "flavour_true", "is_cc", "vtx_true_z"])
    nue = {int(w): z for w, f, c, z in zip(E["window_id"], E["flavour_true"], E["is_cc"],
                                           E["vtx_true_z"]) if abs(f) == 12 and c}
    best = {}
    for i, w in enumerate(Cl["window_id"]):
        w = int(w)
        if w in nue and Cl["is_primary_lepton"][i] and abs(Cl["mc_pdg"][i]) == 11:
            if w not in best or Cl["energy"][i] > Cl["energy"][best[w]]:
                best[w] = i
    r = {k: [] for k in ("z", "tx", "ty", "rx", "ry")}
    for w, i in best.items():
        az = Cl["axis_z"][i]
        r["z"].append(nue[w])
        r["tx"].append(Cl["mc_px"][i] / Cl["mc_pz"][i]); r["ty"].append(Cl["mc_py"][i] / Cl["mc_pz"][i])
        r["rx"].append(Cl["axis_x"][i] / az if az > 0 else 0.0)
        r["ry"].append(Cl["axis_y"][i] / az if az > 0 else 0.0)
    r = {k: np.array(v) for k, v in r.items()}
    t = np.stack([r["tx"], r["ty"], np.ones_like(r["tx"])], 1)
    q = np.stack([r["rx"], r["ry"], np.ones_like(r["rx"])], 1)
    cos = (t * q).sum(1) / np.linalg.norm(t, axis=1) / np.linalg.norm(q, axis=1)
    r["dtheta"] = 1e3 * np.arccos(np.clip(cos, -1, 1))
    r["theta"] = 1e3 * np.arccos(1 / np.linalg.norm(t, axis=1))   # true angle to the beam
    return r


def compare(tag):
    return json.load(open(f"{SCAN}/{tag}/compare.json"))[tag]


# --------------------------------------------------------------------------- summary
def fig_clustering_summary():
    rows = []
    for lab, tag, _, col, mk in ALGS:
        c = compare(tag)
        pn = np.array([x["pur_num"] for x in c]); pd = np.array([x["pur_den"] for x in c])
        cn = np.array([x["comp_num"] for x in c]); cd = np.array([x["comp_den"] for x in c])
        pur = lambda a, b: a.sum() / b.sum()
        f1 = lambda a, b, c_, d: 2 * pur(a, b) * pur(c_, d) / (pur(a, b) + pur(c_, d))
        n = len(c)
        rows.append((lab, col, mk, boot(pur, n, pn, pd), boot(pur, n, cn, cd),
                     boot(f1, n, pn, pd, cn, cd)))
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True)
    y = np.arange(len(rows))[::-1]
    for ax, k, name in zip(axs, (3, 4, 5), ("Purity", "Completeness", "F1")):
        for yi, r in zip(y, rows):
            v, lo, hi = r[k]
            ax.errorbar(v, yi, xerr=[[lo], [hi]], fmt=r[2], color=r[1], mfc=r[1], ms=5, capsize=2, lw=1)
        tv = rows[0][k][0]
        ax.axvline(tv, color="black", ls=":", lw=0.8)
        ax.set_xlabel(name)
    axs[0].set_yticks(y, [r[0] for r in rows])
    axs[0].set_ylim(-0.6, len(rows) - 0.4)
    fig.text(0.99, 0.01, "GENIE ref_a, 2000 interactions; 68 % bootstrap intervals; dotted: truth clustering",
             ha="right", va="bottom", fontsize=6.5, color="#52514e")
    fig.tight_layout()
    save(fig, "fig_clustering_summary")


# --------------------------------------------------------------------------- energy
def fig_energy_ratio():
    sel = {"NC": lambda x: x["klass"] == "NC", "nue": lambda x: x["klass"] == "nue CC"}
    fig = plt.figure(figsize=(7.0, 4.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[2.2, 1.2], hspace=0.35, wspace=0.25)
    bins = np.linspace(0, 1.6, 33)
    for j, (key, qty, true, title) in enumerate((
            ("NC", "E_had", "ehad", r"NC: $E_\mathrm{had}^\mathrm{reco}/E_\mathrm{had}^\mathrm{true}$"),
            ("nue", "E_nu", "enu", r"$\nu_e$ CC: $E_\nu^\mathrm{reco}/E_\nu^\mathrm{true}$"))):
        ax = fig.add_subplot(gs[0, j]); bx = fig.add_subplot(gs[1, j])
        stats = []
        for lab, tag, _, col, mk in ALGS:
            c = [x for x in compare(tag) if sel[key](x) and x[true] > 0]
            r = np.array([x[qty] / x[true] for x in c])
            if lab in MAIN:
                h, e = np.histogram(np.clip(r, bins[0], bins[-1] - 1e-9), bins)
                w = 1.0 / (h.sum() * np.diff(e))
                cen = 0.5 * (e[1:] + e[:-1])
                ax.stairs(h * w, e, color=col, lw=1.2 if lab != "Truth clustering" else 1.0,
                          ls="-" if lab != "Truth clustering" else "--", label=lab)
                ax.errorbar(cen, h * w, yerr=np.sqrt(h) * w, fmt="none", ecolor=col, lw=0.6, capsize=0)
            stats.append((lab, col, mk, boot(np.median, len(r), r), boot(sigma68, len(r), r)))
        ax.axvline(1.0, color="#52514e", lw=0.6, ls=":")
        ax.set_xlabel(title); ax.set_ylabel("Normalised events"); ax.set_xlim(bins[0], bins[-1])
        ax.legend(frameon=False, loc="upper left")
        x = np.arange(len(stats))
        for xi, s in zip(x, stats):
            m, lo, hi = s[3]; sg, slo, shi = s[4]
            bx.errorbar(xi - 0.12, m, yerr=[[lo], [hi]], fmt=s[2], color=s[1], mfc=s[1], ms=4, capsize=2, lw=1)
            bx.errorbar(xi + 0.12, sg, yerr=[[slo], [shi]], fmt=s[2], color=s[1], mfc="white", ms=4, capsize=2, lw=1)
        bx.axhline(1.0, color="#52514e", lw=0.6, ls=":")
        bx.set_xticks(x, [s[0].replace(" clustering", "") for s in stats], rotation=35, ha="right")
        bx.set_ylabel("median (filled)\n" + r"$\sigma_{68}$ (open)")
        bx.set_ylim(0, 1.2)
    fig.subplots_adjust(bottom=0.2)
    fig.text(0.01, 0.005, "GENIE ref_a; errors: Poisson (histograms), 68 % bootstrap (median, $\\sigma_{68}$). "
             "Truth clustering (dashed) is drawn under the others.", ha="left", va="bottom", fontsize=6.5,
             color="#52514e")
    save(fig, "fig_energy_ratio")


# --------------------------------------------------------------------------- direction
def fig_electron_direction():
    base = electrons("truth")
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
    regs = ["All"] + REGIONS
    # beam-axis baseline: the true angle itself
    for ax, suffix, title in zip(axs, ("", "_prior"), ("Fitted axis", "Fitted axis + beam prior (0.07 rad)")):
        for k, rg in enumerate(regs):
            m = np.ones(len(base["z"]), bool) if k == 0 else region(base["z"]) == k - 1
            v, lo, hi = boot(q68, m.sum(), base["theta"][m])
            ax.fill_between([k - 0.4, k + 0.4], v - lo, v + hi, color="#c3c2b7", alpha=0.6, lw=0,
                            label="Beam axis (no measurement)" if k == 0 else None)
        sel = [a for a in ALGS if a[0] in MAIN]
        for j, (lab, tag, _, col, mk) in enumerate(sel):
            t = tag + suffix
            if not os.path.exists(f"{SCAN}/{t}/ShipPFA_genie.root"):
                continue
            r = electrons(t)
            for k, rg in enumerate(regs):
                m = np.ones(len(r["z"]), bool) if k == 0 else region(r["z"]) == k - 1
                v, lo, hi = boot(q68, m.sum(), r["dtheta"][m])
                ax.errorbar(k + (j - (len(sel) - 1) / 2) * 0.14, v, yerr=[[lo], [hi]], fmt=mk,
                            color=col, mfc=col, ms=4.5, capsize=2, lw=1, label=lab if k == 0 else None)
        ax.set_xticks(range(len(regs)), [f"{g}\n(n={int((region(base['z']) == i - 1).sum()) if i else len(base['z'])})"
                                         for i, g in enumerate(regs)])
        ax.set_title(title)
        ax.set_xlim(-0.5, len(regs) - 0.5)
    axs[0].set_ylabel(r"$\delta\theta_e$ 68 % quantile [mrad]")
    axs[0].set_ylim(0, None)
    axs[1].legend(frameon=False, fontsize=6.8, loc="upper left")
    fig.text(0.99, 0.0, r"GENIE ref_a, $\nu_e$ CC by true vertex detector; 68 % bootstrap intervals",
             ha="right", va="bottom", fontsize=6.5, color="#52514e")
    fig.tight_layout()
    save(fig, "fig_electron_direction")


def fig_prior_bias():
    edges = np.array([0, 30, 60, 100, 160, 300, 1000])
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7))
    for lab, tag, col, mk in (("NuCLUE", "nuclue_default", C[0], "o"), ("Truth clustering", "truth", "black", "s")):
        for suffix, ls, fill in (("", "-", col), ("_prior", "--", "white")):
            if not os.path.exists(f"{SCAN}/{tag}{suffix}/ShipPFA_genie.root"):
                continue
            r = electrons(tag + suffix)
            cen, v, lo, hi, b, blo, bhi = [], [], [], [], [], [], []
            for a, z in zip(edges[:-1], edges[1:]):
                m = (r["theta"] >= a) & (r["theta"] < z)
                if m.sum() < 8:
                    continue
                cen.append(np.sqrt(max(a, 10) * z))
                x = boot(np.median, m.sum(), r["dtheta"][m]); v.append(x[0]); lo.append(x[1]); hi.append(x[2])
                # bias of the polar angle: reconstructed minus true [mrad]
                th_r = 1e3 * np.arctan(np.hypot(r["rx"][m], r["ry"][m]))
                y = boot(np.median, m.sum(), th_r - r["theta"][m]); b.append(y[0]); blo.append(y[1]); bhi.append(y[2])
            name = f"{lab}{' + prior' if suffix else ''}"
            axs[0].errorbar(cen, v, yerr=[lo, hi], fmt=mk + ls, color=col, mfc=fill, ms=4.5, capsize=2, lw=1, label=name)
            axs[1].errorbar(cen, b, yerr=[blo, bhi], fmt=mk + ls, color=col, mfc=fill, ms=4.5, capsize=2, lw=1, label=name)
    for ax in axs:
        ax.set_xscale("log"); ax.set_xlabel(r"true electron angle to the beam $\theta_e$ [mrad]")
        ax.set_xticks([20, 50, 100, 200, 500], ["20", "50", "100", "200", "500"])
        ax.minorticks_off()
    axs[0].set_ylabel(r"median $\delta\theta_e$ [mrad]"); axs[0].set_ylim(0, None)
    axs[1].set_ylabel(r"median $\theta_e^\mathrm{reco}-\theta_e^\mathrm{true}$ [mrad]")
    axs[1].axhline(0, color="#52514e", lw=0.6, ls=":")
    axs[0].legend(frameon=False, fontsize=6.8)
    fig.text(0.99, 0.0, r"GENIE ref_a, $\nu_e$ CC; 68 % bootstrap intervals", ha="right", va="bottom",
             fontsize=6.5, color="#52514e")
    fig.tight_layout()
    save(fig, "fig_prior_bias")


# --------------------------------------------------------------------------- zones
GUNS = [("e-_5GeV", r"e$^-$ 5 GeV", 5.0), ("gamma_5GeV", r"$\gamma$ 5 GeV", 5.0),
        ("pi+_10GeV", r"$\pi^+$ 10 GeV", 10.0), ("proton_1.5GeV", "p 1.5 GeV", 1.5)]


def gun_events(path):
    """Per event: completeness (energy of the gun particle in its best cluster over all its
    clustered energy) and E_lead / ... the leading cluster energy."""
    Cl = ROOT.RDataFrame("Clusters3D", path).AsNumpy(["window_id", "energy", "mc_index", "mc_purity"])
    ev = {}
    for w, e, m, p in zip(Cl["window_id"], Cl["energy"], Cl["mc_index"], Cl["mc_purity"]):
        ev.setdefault(int(w), []).append((e, int(m), p))
    comp, lead = [], []
    for cl in ev.values():
        dom = {}
        for e, m, p in cl:
            dom[m] = dom.get(m, 0.0) + e * p
        g = max(dom, key=dom.get)            # the gun particle: most dominant energy
        own = [e * p for e, m, p in cl if m == g]
        comp.append(max(own) / sum(own))
        lead.append(max(e for e, _, _ in cl))
    return np.array(comp), np.array(lead)


def fig_zones(geo):
    algs = [a for a in ALGS if a[0] in MAIN + ["CyberClusterMod", "ArborHits"]]
    fig, axs = plt.subplots(len(GUNS), 2, figsize=(7.0, 1.75 * len(GUNS)), sharex=True)
    for gi, (gun, gname, egun) in enumerate(GUNS):
        for j, (lab, _, ztag, col, mk) in enumerate(algs):
            for k, zone in enumerate("ABC"):
                p = f"{ZONES}/{geo}/{zone}/{gun}/r3/ShipPFA_{ztag}.root"
                if not os.path.exists(p):
                    continue
                comp, lead = gun_events(p)
                xo = k + (j - (len(algs) - 1) / 2) * 0.1
                v, lo, hi = boot(np.mean, len(comp), comp)
                axs[gi, 0].errorbar(xo, v, yerr=[[lo], [hi]], fmt=mk, color=col, mfc=col, ms=4, capsize=1.5,
                                    lw=0.9, label=lab if (gi == 0 and k == 0) else None)
                r = lead / egun
                v, lo, hi = boot(np.median, len(r), r)
                axs[gi, 1].errorbar(xo, v, yerr=[[lo], [hi]], fmt=mk, color=col, mfc=col, ms=4, capsize=1.5, lw=0.9)
        axs[gi, 0].set_ylabel(f"{gname}\ncompleteness")
        axs[gi, 1].set_ylabel(r"median $E_\mathrm{lead}/E_\mathrm{true}$")
        axs[gi, 1].axhline(1.0, color="#52514e", lw=0.6, ls=":")
    for ax in axs[-1]:
        ax.set_xticks(range(3), ["A: mid SiTarget", "B: 20 layers\nbefore SiPad", "C: 10 layers\nbefore SiPad"])
        ax.set_xlim(-0.5, 2.5)
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 1.02))
    fig.text(0.99, 0.0, f"Particle guns, geometry {geo}; 68 % bootstrap intervals", ha="right", va="bottom",
             fontsize=6.5, color="#52514e")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save(fig, f"fig_zones_{geo}")


if __name__ == "__main__":
    which = os.environ.get("FIGS", "summary,energy,direction,bias,zones").split(",")
    if "summary" in which: fig_clustering_summary()
    if "energy" in which: fig_energy_ratio()
    if "direction" in which: fig_electron_direction()
    if "bias" in which: fig_prior_bias()
    if "zones" in which:
        for g in ("base", "t00184"): fig_zones(g)
