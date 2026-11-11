"""One row per scanned clustering configuration (launch_scan.sh outputs).
Usage: scan_summary.py scan_dir out.json"""
import glob, json, os, re, sys

rows = []
for d in sorted(glob.glob(os.path.join(sys.argv[1], "*/"))):
    tag = os.path.basename(d.rstrip("/"))
    r = {"tag": tag, "done": os.path.isfile(d + "DONE")}
    try:
        r["config"] = open(d + "config.txt").read().strip()
        c = open(d + "compare.txt").read()
        m = re.search(r"3D clusters/event mean ([\d.]+)", c); r["clusters"] = float(m.group(1))
        m = re.search(r"purity \(E-weighted\) ([\d.]+)\s+completeness \(non-muon, E-weighted\) ([\d.]+)", c)
        r["purity"], r["completeness"] = float(m.group(1)), float(m.group(2))
        m = re.search(r"unclustered E \(calibrated\) / 3D E \(raw\) summed: ([\d.]+) / ([\d.]+)", c)
        r["e_uncl"], r["e_3d"] = float(m.group(1)), float(m.group(2))
        m = re.search(r"NC\s+E_had/true median ([\d.]+)", c); r["ehad_nc"] = float(m.group(1))
        m = re.search(r"nue CC\s+E_nu/true median ([\d.]+) sigma68 ([\d.]+)", c)
        r["enu_nue"], r["enu_nue_s68"] = float(m.group(1)), float(m.group(2))
    except Exception:
        pass
    try:
        for line in open(d + "guns.txt"):
            m = re.search(r"pfa_(\S+)\.root\s+3D/ev\s+([\d.]+)\s+lead share ([\d.]+)\s+completeness ([\d.]+)", line)
            if m:
                r["compl_" + m.group(1)] = float(m.group(4)); r["n3d_" + m.group(1)] = float(m.group(2))
    except Exception:
        pass
    try:
        mo = json.load(open(d + "mobo.json"))
        r["dtheta_e_q68"] = mo.get("dtheta_e_q68"); r["eff_e_cluster"] = mo.get("eff_e_cluster")
    except Exception:
        pass
    try:
        r["seconds"] = int(open(d + "job6_seconds.txt").read())
    except Exception:
        pass
    rows.append(r)
json.dump(rows, open(sys.argv[2], "w"), indent=1)
cols = ["clusters", "purity", "completeness", "compl_e-_5GeV", "compl_pi+_10GeV", "dtheta_e_q68", "ehad_nc", "enu_nue", "seconds"]
print(f"{'config':22s} " + " ".join(f"{c[:12]:>12s}" for c in cols))
for r in rows:
    print(f"{r['tag']:22s} " + " ".join(f"{r[c]:12.3f}" if isinstance(r.get(c), (int, float)) and r.get(c) is not None else f"{'-':>12s}" for c in cols))
