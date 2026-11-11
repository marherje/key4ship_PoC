# Standalone reproducer: k4CLUE's ClueGaudiAlgorithmWrapper3D on a podio file of
# CalorimeterHits (SNDClusterPointHits, cellID encoding "layer:0:16,side:16:2,point:18:24",
# all layer fields 0), with an empty endcap collection. No other library is needed.
#
#   INPUT_FILE=points_40ev_full.root k4run run_k4clue_repro.py
#
# With k4CLUE 01-00-09 (key4hep 2026-02-01) the job aborts with
#   "malloc.c:4165 (_int_malloc): assertion failed" in event 19 (966 hits), the first
# event with more hits than any before it (max 186); starting at that event
# (--IOSvc.FirstEventEntry 18) it runs through.
import os

from Configurables import EventDataSvc
from k4FWCore import ApplicationMgr, IOSvc
from k4clue.ClueGaudiAlgorithmWrapperConf import ClueGaudiAlgorithmWrapper3D
from Gaudi.Configuration import INFO

iosvc = IOSvc("IOSvc")
iosvc.Input = [os.environ["INPUT_FILE"]]
iosvc.Output = os.environ.get("OUTPUT_FILE", "k4clue_repro_out.root")
iosvc.outputCommands = ["drop *", "keep CLUEClusters"]

clue = ClueGaudiAlgorithmWrapper3D("K4CLUE3D")
# 01-00-09 takes lists, 01-01-00 strings
for prop, value in (("BarrelCaloHitsCollection", "SNDClusterPointHits"),
                    ("EndcapCaloHitsCollection", "SNDClusterNoHits"),
                    ("OutputClusters", "CLUEClusters"),
                    ("OutputClustersAsHits", "CLUEClustersAsHits")):
    try:
        setattr(clue, prop, [value])
    except Exception:
        setattr(clue, prop, value)
clue.CriticalDistance = 1.0
clue.FollowerDistance = 1.0
clue.MinLocalDensity = 0.04
clue.OutputLevel = INFO

ApplicationMgr(TopAlg=[clue], EvtSel="NONE", EvtMax=-1,
               ExtSvc=[EventDataSvc("EventDataSvc")], OutputLevel=INFO)
