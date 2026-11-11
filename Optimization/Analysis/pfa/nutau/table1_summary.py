"""Table 1 (reconstruction ceilings), tau-kink and lepton numbers from table1_events.py records,
with bootstrap statistical uncertainties.

Every number is computed on the merged per-event records; its uncertainty is the standard
deviation over NBOOT bootstrap replicas (events resampled with replacement, so particles and
cells of one event move together). Oracle differences (fractional - pure) are bootstrapped as
pairs on the same replicas, which is what says whether 0.70 vs 0.71 is a real difference.

    table1_summary.py out_prefix records1.jsonl [records2.jsonl ...]   env: NBOOT (default 500)
Writes out_prefix.txt (readable) and out_prefix.json (values and errors).
"""
import collections
import json
import os
import sys

import numpy as np

NBOOT = int(os.environ.get("NBOOT", "500"))
VTX = ("classical", "current", "hard", "frac")
IPL = ("current", "hard", "frac")
EL = ("classical", "pfa", "hard")
DETS = ("HGC", "MGC", "MTC")
CHANNELS = ("tau->e", "tau->mu", "tau->h", "tau->3h")


def s68(x):
    return (np.quantile(x, 0.84) - np.quantile(x, 0.16)) / 2 if len(x) > 2 else float("nan")


def metrics(ev):
    m = {}
    n = len(ev)
    for lvl in VTX:
        off = [e["vtx"][lvl] for e in ev if e["vtx"].get(lvl) is not None]
        a = np.array(off) if off else np.zeros((0, 3))
        m[f"vtx_found_{lvl}"] = len(off) / n
        m[f"vtx_1mm_{lvl}"] = float(np.sum(np.abs(a[:, 2]) < 1)) / n if len(a) else 0.0
        m[f"vtx_5mm_{lvl}"] = float(np.sum(np.abs(a[:, 2]) < 5)) / n if len(a) else 0.0
        for k, ax in enumerate("xyz"):
            m[f"vtx_s68{ax}_{lvl}"] = float(s68(a[:, k])) if len(a) else float("nan")
    for lvl in IPL:
        x = np.array([v for e in ev for v in e["ip"][lvl]])
        m[f"ip_median_{lvl}"] = float(np.median(x)) if len(x) else float("nan")
        m[f"ip_05_{lvl}"] = float(np.mean(x < 0.5)) if len(x) else float("nan")
        m[f"ip_n_{lvl}"] = len(x)
    for det in DETS:
        E = sum(e["energy"][det]["E"] for e in ev)
        if E <= 0:
            continue
        m[f"E_mixed_{det}"] = sum(e["energy"][det]["mixed"] for e in ev) / E
        m[f"E_pfa_uncl_{det}"] = sum(e["energy"][det]["pfa_uncl"] for e in ev) / E
        for lvl in EL:
            m[f"E_wrong_{lvl}_{det}"] = sum(e["energy"][det][lvl] for e in ev) / E
    for lvl in EL:
        t = [e["tail"][lvl] for e in ev if e["tail"][lvl][0] > 0]
        m[f"tail_{lvl}"] = float(np.mean([x[1] > 0 for x in t])) if t else float("nan")
    lep = [e for e in ev if "lepton" in e and e["lepton"][0] > 0]
    m["lep_shared_all"] = float(np.mean([e["lepton"][1] / e["lepton"][0] for e in lep])) if lep else float("nan")
    for ch in ("tau->e",):
        s = [e["lepton"][1] / e["lepton"][0] for e in lep if e["chan"] == ch]
        m[f"lep_shared_{ch}"] = float(np.mean(s)) if s else float("nan")
    # lepton (tau visible products) versus hadronic system, CC events
    sp = [e for e in ev if "split" in e and e["split"]["EL"] > 0]
    m["split_n"] = len(sp)
    for lvl in EL:
        for det in DETS:
            E = sum(e["energy"][det]["E"] for e in sp)
            if E > 0:
                m[f"split_wrong_{lvl}_{det}"] = sum(e["split"][lvl]["wrong"].get(det, 0.0) for e in sp) / E
        m[f"split_EL10_{lvl}"] = float(np.mean(
            [abs(e["split"][lvl]["EL_reco"] - e["split"]["EL"]) / e["split"]["EL"] > 0.10 for e in sp])) if sp else float("nan")
    # kink
    tau = [e for e in ev if "kink" in e]
    m["n_nutau_cc"] = len(tau)
    prompt = np.array([v for e in tau if e["kink"]["prompt"] for v in e["kink"]["prompt"]])
    cuts = {p: float(np.quantile(prompt, 1 - p)) if len(prompt) else float("inf") for p in (0.05, 0.01)}
    for p, cut in cuts.items():
        m[f"kink_cut_{int(p * 100)}"] = cut
    for ch in ("all",) + CHANNELS:
        s = [e for e in tau if ch == "all" or e["chan"] == ch]
        if not s:
            continue
        fl = np.array([e["kink"]["flight"] for e in s if e["kink"]["flight"] is not None])
        m[f"tau_n_{ch}"] = len(s)
        m[f"tau_flight2_{ch}"] = float(np.mean(fl > 2)) if len(fl) else float("nan")
        m[f"tau_flight3_{ch}"] = float(np.mean(fl > 3)) if len(fl) else float("nan")
        with_v = [e for e in s if e["kink"]["oracle"] is not None]
        m[f"tau_oraclevtx_{ch}"] = len(with_v) / len(s)
        for p, cut in cuts.items():
            tag = [any(x > cut for x in e["kink"]["oracle"]) for e in with_v]
            m[f"kink_{int(p * 100)}_ofvtx_{ch}"] = float(np.mean(tag)) if tag else float("nan")
            m[f"kink_{int(p * 100)}_ofall_{ch}"] = float(np.sum(tag)) / len(s)
    # paired oracle differences
    m["d_vtx_1mm"] = m["vtx_1mm_frac"] - m["vtx_1mm_hard"]
    m["d_ip_05"] = m["ip_05_frac"] - m["ip_05_hard"]
    m["d_ip_median"] = m["ip_median_frac"] - m["ip_median_hard"]
    m["d_vtx_s68z"] = m["vtx_s68z_frac"] - m["vtx_s68z_hard"]
    return m


def main():
    out = sys.argv[1]
    ev = []
    for p in sys.argv[2:]:
        ev += [json.loads(line) for line in open(p) if line.strip()]
    central = metrics(ev)
    rng = np.random.default_rng(12345)
    reps = collections.defaultdict(list)
    for _ in range(NBOOT):
        idx = rng.integers(0, len(ev), len(ev))
        for k, v in metrics([ev[i] for i in idx]).items():
            reps[k].append(v)
    err = {k: float(np.nanstd(v)) for k, v in reps.items()}
    json.dump({"n_events": len(ev), "nboot": NBOOT, "value": central, "error": err}, open(out + ".json", "w"), indent=1)

    def f(k, pct=False, d=2):
        v, e = central.get(k, float("nan")), err.get(k, float("nan"))
        if pct:
            return f"{100 * v:.{d}f} ± {100 * e:.{d}f} %"
        return f"{v:.{d}f} ± {e:.{d}f}"

    L = [f"events with the true vertex in the HGC: {len(ev)} ({NBOOT} bootstrap replicas)", "",
         "VERTEX            classical          current            oracle pure        oracle fractional"]
    for key, lab, d in (("vtx_found", "found", 3), ("vtx_1mm", "within 1 mm", 3), ("vtx_5mm", "within 5 mm", 3),
                        ("vtx_s68x", "s68 x [mm]", 3), ("vtx_s68y", "s68 y [mm]", 3), ("vtx_s68z", "s68 z [mm]", 3)):
        L.append(f"{lab:16s} " + "  ".join(f"{f(f'{key}_{lvl}', d=d):>18s}" for lvl in VTX))
    L.append("IP (charged primaries)                current            oracle pure        oracle fractional")
    L.append(f"{'median [mm]':36s} " + "  ".join(f"{f(f'ip_median_{lvl}', d=3):>18s}" for lvl in IPL))
    L.append(f"{'fraction < 0.5 mm':36s} " + "  ".join(f"{f(f'ip_05_{lvl}', d=3):>18s}" for lvl in IPL))
    L.append(f"{'n particles':36s} " + "  ".join(f"{central[f'ip_n_{lvl}']:>18d}" for lvl in IPL))
    L.append("oracle fractional - pure (paired): "
             f"within 1 mm {f('d_vtx_1mm', d=3)}; IP<0.5 {f('d_ip_05', d=3)}; "
             f"IP median {f('d_ip_median', d=4)} mm; s68 z {f('d_vtx_s68z', d=3)} mm")
    L += ["", "ENERGY to the wrong particle   classical            current PFA          oracle pure"]
    for det in DETS:
        if f"E_wrong_hard_{det}" in central:
            L.append(f"{det:30s} " + "  ".join(f"{f(f'E_wrong_{lvl}_{det}', pct=True, d=1):>20s}" for lvl in EL))
    L.append(f"{'events with a particle >10% off':30s} " + "  ".join(f"{f(f'tail_{lvl}', pct=True, d=1):>20s}" for lvl in EL))
    L.append("energy in cells shared by >1 particle: " + "; ".join(
        f"{det} {f(f'E_mixed_{det}', pct=True, d=1)}" for det in DETS if f"E_mixed_{det}" in central))
    L.append("current PFA energy in no object: " + "; ".join(
        f"{det} {f(f'E_pfa_uncl_{det}', pct=True, d=1)}" for det in DETS if f"E_pfa_uncl_{det}" in central))
    if central.get("split_n"):
        L.append(f"LEPTON vs HADRONIC SYSTEM (CC events: {central['split_n']}), energy to the wrong group:")
        for det in DETS:
            if f"split_wrong_hard_{det}" in central:
                L.append(f"  {det:28s} " + "  ".join(f"{f(f'split_wrong_{lvl}_{det}', pct=True, d=1):>20s}" for lvl in EL))
        L.append(f"  {'events, lepton energy >10% off':28s} " + "  ".join(f"{f(f'split_EL10_{lvl}', pct=True, d=1):>20s}" for lvl in EL))
    L.append(f"lepton energy in cells shared with hadrons (CC): all {f('lep_shared_all', pct=True, d=1)}; "
             f"tau->e {f('lep_shared_tau->e', pct=True, d=1)}")
    L += ["", f"TAU KINK (nu_tau CC events: {central['n_nutau_cc']}); prompt-IP cuts: 5 % -> "
          f"{central['kink_cut_5']:.3f} mm, 1 % -> {central['kink_cut_1']:.3f} mm",
          "channel      n     flight>2mm        flight>3mm       oracle vtx     kink 5% (of all)   kink 1% (of all)"]
    for ch in ("all",) + CHANNELS:
        if f"tau_n_{ch}" not in central:
            continue
        L.append(f"{ch:9s} {central[f'tau_n_{ch}']:5d}  {f(f'tau_flight2_{ch}', pct=True, d=0):>15s}  "
                 f"{f(f'tau_flight3_{ch}', pct=True, d=0):>15s}  {f(f'tau_oraclevtx_{ch}', pct=True, d=0):>13s}  "
                 f"{f(f'kink_5_ofall_{ch}', pct=True, d=1):>17s}  {f(f'kink_1_ofall_{ch}', pct=True, d=1):>17s}")
    open(out + ".txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
