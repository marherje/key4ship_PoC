# Overlay for the single-particle calibration guns (phase 1.3/1.4 of
# docs/snd_pfa_plan.md). Same single-source conversion the GENIE pipeline
# does, but reading and writing on EOS: these samples are ~370 MB of input
# and the AFS quota is 10 GB.
#
#   INPUT_FILE=<gun.edm4hep.root> OUTPUT_FILE=<events.root> k4run job1_overlay.py

import os

from k4FWCore import ApplicationMgr
from Configurables import EventOverlay

overlay = EventOverlay("EventOverlay")
overlay.InputFiles = [os.environ["INPUT_FILE"]]
overlay.SourceIDs           = [1]
overlay.CollectionsSiTarget = ['SiTargetHits']
overlay.CollectionsSiPad    = ['SiPadHits']
overlay.CollectionsMTC      = ['MTCDetHits']
overlay.MaxEventsPerSource  = int(os.environ.get("MAX_EVENTS", "0"))
overlay.OutputFile          = os.environ["OUTPUT_FILE"]

# Minimal digitization (smearing per technology + 0.5 MIP cut), constants in
# simulation/geometry/snd_digitization.py; SND_DIGITIZE=0 turns it off.
import sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / "simulation" / "geometry"))
import snd_digitization
snd_digitization.configure_overlay(overlay)

ApplicationMgr(EvtSel="NONE", EvtMax=1, TopAlg=[overlay], ExtSvc=[])
