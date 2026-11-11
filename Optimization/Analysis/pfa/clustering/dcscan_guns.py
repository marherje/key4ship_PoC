"""Fragmentation of single-particle showers vs CLUE3D critical distance.
Usage: dcscan_guns.py pfa1.root [pfa2.root ...]  -> per file: 3D clusters/event,
leading-cluster share of the 3D energy, completeness of the gun particle (largest
share of its clustered hit energy in one 3D cluster)."""
import sys, numpy as np
from pathlib import Path as _Path
_HERE = _Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent))
from podio.root_io import Reader
from pfa_truth import TruthJoin
for path in sys.argv[1:]:
    ev = Reader(path).get("events")
    n3, lead, comp = [], [], []
    for i in range(min(300, len(ev))):
        f = ev[i]
        tj = TruthJoin(f)
        had = list(f.get("HadronicClusters"))
        n3.append(len(had))
        if not had:
            del f; continue
        E = sum(c.getEnergy() for c in had)
        lead.append(max(c.getEnergy() for c in had) / E)
        gun = next((k for k, p in enumerate(tj.mcs) if p.getGeneratorStatus() == 1), -1)
        tot, best = 0.0, 0.0
        for c in had:
            s = 0.0
            for lc in c.getClusters():
                for h in lc.getHits():
                    s += tj.cell_truth(h.getCellID()).get(gun, 0.0)
            tot += s; best = max(best, s)
        if tot > 0: comp.append(best / tot)
        del f
    print(f"{path.split('/')[-1]:40s} 3D/ev {np.median(n3):5.1f}  lead share {np.median(lead):.3f}  completeness {np.mean(comp):.3f}")
