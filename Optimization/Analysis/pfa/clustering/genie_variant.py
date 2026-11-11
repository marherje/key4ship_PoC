"""GENIE interactions generated on one geometry and simulated with ddsim, keeping the files.

The same generation a MOBO trial runs (Optimization/mobo/src/mobo/ship/payload.py:
geoConverter -> GDML frame shift -> gevgen_fnal -> gst -> HepMC -> ddsim), so the
interactions are sampled over THIS geometry's material and the frame shift follows its
layout (MTC front anchored at its FairShip position). For a reference sample such as the
study's baseline, not for a trial.

Usage (on a batch node, key4hep sourced): genie_variant.py <workdir> <geometry.xml> <nevents> [seed]
KEEP_ALL=1 keeps every Geant4 particle in MCParticles (a tau's decay products); GENIE_FLUX and
GENIE_FLAVOURS (e.g. 16,-16) choose the flux and the flavours, as for run_gevgen.sh.
Writes <workdir>/output_genie.edm4hep.root (+ genie/, the HepMC and the logs).
"""
import importlib.util
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
spec_path = REPO / "Optimization" / "mobo" / "src" / "mobo" / "ship" / "payload.py"
s = importlib.util.spec_from_file_location("snd_payload", spec_path)
payload = importlib.util.module_from_spec(s)
s.loader.exec_module(payload)

workdir = Path(sys.argv[1]).resolve()
workdir.mkdir(parents=True, exist_ok=True)
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 2026
spec = {
    "trial_id": seed,
    "seed": seed,
    "nevents": int(sys.argv[3]),
    "keep_all_particles": os.environ.get("KEEP_ALL") == "1",
    "compact": str(Path(sys.argv[2]).resolve()),
    "parse_geometry": str(REPO / "simulation" / "geometry" / "parse_geometry.py"),
    "run_sim": str(REPO / "Optimization" / "Simulation" / "run_scripts" / "run_sim_genie.py"),
    "sim_file": "output_genie.edm4hep.root",
    "genie": {
        "run_gevgen": str(REPO / "simulation" / "run_script" / "run_gevgen.sh"),
        "shift_gdml": str(REPO / "simulation" / "geometry" / "gdml" / "shift_gdml_frame.py"),
        "convert": str(REPO / "simulation" / "run_script" / "genie_gst_to_hepmc.py"),
        # The MTC front stays where it is on the beam line (2576.1 cm in FairShip);
        # the silicon grows upstream of it (fixed layout, 2026-10-23).
        "mtc_front_fairship_cm": 2576.1,
        "world_half_size_m": 20.0,
    },
}
env = os.environ.copy()
hepmc, n, pot = payload.generate(spec, workdir, env)
print(f"generated {n} interactions, POT {pot}")
sim = payload.simulate(spec, workdir, env, hepmc=hepmc)
print("simulated", sim)
