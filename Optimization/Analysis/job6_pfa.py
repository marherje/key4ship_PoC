# ---------------------------------------------------------------------------
# MOBO port of gaudi_jobs/genie_pipeline/job6_pfa.py.
#
# Identical physics and identical tuning -- the file is generated from that one
# and every comment explaining a value is preserved verbatim. Only the things
# an optimization run needs are different:
#   * the geometry comes from $SND_COMPACT (the variant being evaluated), not
#     from the committed baseline -- the sampling weights, the iron profile and
#     the layer sequence of the PFA all follow it,
#   * verbosity comes from $SND_OUTPUT_LEVEL, because at DEBUG one trial writes
#     hundreds of MB of log,
#   * the files are the bare names of the trial directory
#     (tracks_seq.edm4hep.root -> pfa_seq.edm4hep.root).
# Keep the two in sync: this is the PFA chain the optimizer scores.
# ---------------------------------------------------------------------------
import os as _os
from pathlib import Path as _Path
from Gaudi.Configuration import DEBUG as _DEBUG, INFO as _INFO, \
                                WARNING as _WARNING, ERROR as _ERROR
_LEVELS = {"DEBUG": _DEBUG, "INFO": _INFO, "WARNING": _WARNING, "ERROR": _ERROR}
OUTPUT_LEVEL = _LEVELS.get(_os.environ.get("SND_OUTPUT_LEVEL", "INFO").upper(), _INFO)
_REPO = _Path(__file__).resolve().parents[2]
COMPACT = _os.environ.get(
    "SND_COMPACT", str(_REPO / "simulation" / "geometry" / "SND_compact.xml"))

# SND-PFA over the sequential tracking output (docs/snd_pfa_plan.md).
#
#   k4run job6_pfa.py       # tracks_seq.edm4hep.root -> pfa_seq.edm4hep.root
#
# Reads the windowed hits, the measurements and the tracks that job4 wrote, and
# runs the particle-flow stages on them: hits -> layer clusters -> muon ->
# PFOs, with the truth clusters alongside as the ceiling.

import os

from k4FWCore import ApplicationMgr, IOSvc
from Configurables import SNDCaloHitBuilder, SNDLayerClusterer, \
                          SNDTruthClusterer, SNDMuonFinder, SNDPFOBuilder, \
                          SNDHadronicClusterer, SNDClusterOnsetFinder
from Gaudi.Configuration import INFO
import sys
from pathlib import Path

sys.path.insert(0, str(_REPO / "simulation" / "geometry"))
from parse_geometry import SNDGeometry
geo = SNDGeometry(COMPACT)

iosvc = IOSvc()
iosvc.Input = ["tracks_seq.edm4hep.root"]
iosvc.Output = "pfa_seq.edm4hep.root"

builder = SNDCaloHitBuilder("SNDCaloHitBuilder")
builder.InputCollections = [
    "SiTargetHitsWindowed",
    "SiPadHitsWindowed",
    "MTCSciFiHitsWindowed",
    "MTCScintHitsWindowed",
]
# Same descriptors the measurement converters use, straight from the compact.
builder.ReadoutDescriptors = [
    geo.bitfields["SiTargetHits"],
    geo.bitfields["SiPadHits"],
    geo.bitfields["MTCDetHits"],
    geo.bitfields["MTCDetHits"],
]
builder.DetectorIDs = [0, 1, 2, 2]
builder.OutputCollections = [
    "SiTargetCaloHits",
    "SiPadCaloHits",
    "MTCSciFiCaloHits",
    "MTCScintCaloHits",
]
builder.OutputLinkCollections = [
    "SiTargetCaloHitLinks",
    "SiPadCaloHitLinks",
    "MTCSciFiCaloHitLinks",
    "MTCScintCaloHitLinks",
]
builder.ThresholdMIP = 0.5
# 1 MIP per plane = the Landau MPV of a 10 GeV muon; the same constants the
# digitizer (job1) cuts with, from simulation/geometry/snd_digitization.py.
import snd_digitization
builder.MIPEnergyOverride = snd_digitization.mip_override_entries()
builder.MTCLayersPerStation = geo.mtc_n_layers
# The sampling weights come from the material the compact really has in front
# of each sensitive plane, so they follow a MOBO variant's tungsten thickness
# instead of being frozen at the baseline's.
builder.CompactFile = COMPACT
builder.WeightMode = "sampling"
# Fitted in phase 1.4 on the single-particle guns.
#
# ECAL: E_vis / E_true came out 0.660 for electrons, i.e. the sampling weights
# recover two thirds of an EM shower and this closes the rest. With it applied
# the response is exact across 1-20 GeV (0.99, 1.97, 5.01, 10.00, 20.00 GeV).
#
# MTC: fitted on the guns fired from INSIDE MTC40 (z = +200 mm), which is
# where most GENIE neutrinos interact -- the iron outweighs the SiTarget
# tungsten about five to one. Pions fired from the SiTarget leave under 3 % of
# their energy in the MTC, so they cannot constrain it. Its response is also
# more linear than the silicon's (5.1 % against 15.1 % worst residual over
# 2-40 GeV), which is worth knowing when E_had is built in phase 4.
builder.GlobalScaleECAL = 1.51601
builder.GlobalScaleMTC = 1.31372
builder.OutputLevel = OUTPUT_LEVEL

# One clusterer per collection: the cuts differ between 75 um strips, 5.5 mm
# pads and 50 mm tiles, and keeping the outputs separate lets a later stage
# ask for one detector's clusters without filtering.
CLUSTERERS = [
    # name,          input,               output,                 det, gap, seed
    ("SiTarget",  "SiTargetCaloHits",  "SiTargetLayerClusters",  0, 1, 2.0),
    ("SiPad",     "SiPadCaloHits",     "SiPadLayerClusters",     1, 0, 2.0),
    ("MTCSciFi",  "MTCSciFiCaloHits",  "MTCSciFiLayerClusters",  2, 1, 2.0),
    ("MTCScint",  "MTCScintCaloHits",  "MTCScintLayerClusters",  2, 0, 2.0),
]
READOUT = {0: geo.bitfields["SiTargetHits"], 1: geo.bitfields["SiPadHits"],
           2: geo.bitfields["MTCDetHits"]}

clusterers = []
for name, inColl, outColl, det, gap, seed in CLUSTERERS:
    alg = SNDLayerClusterer(f"LayerClusterer_{name}")
    alg.InputCollection = inColl
    alg.OutputCollection = outColl
    alg.ReadoutDescriptor = READOUT[det]
    alg.DetectorID = det
    alg.MTCLayersPerStation = geo.mtc_n_layers
    alg.MaxGapChannels = gap
    alg.SeedMIP = seed
    alg.OutputLevel = OUTPUT_LEVEL
    clusterers.append(alg)

# One cluster per MC particle: the ceiling every later stage is measured
# against (CyberPFA's TruthClusteringAlg).
truth = SNDTruthClusterer("SNDTruthClusterer")
truth.HitCollections = ["SiTargetCaloHits", "SiPadCaloHits",
                        "MTCSciFiCaloHits", "MTCScintCaloHits"]
truth.SimCollections = ["SiTargetHitsWindowed", "SiPadHitsWindowed",
                        "MTCSciFiHitsWindowed", "MTCScintHitsWindowed"]
truth.ParticleIDParameters = ["SiTargetContribParticleIDs",
                              "SiPadContribParticleIDs",
                              "MTCSciFiContribParticleIDs",
                              "MTCScintContribParticleIDs"]
truth.OutputCollection = "TruthClusters"
truth.InputFile = iosvc.Input[0]
truth.OutputLevel = OUTPUT_LEVEL

# Muon finding: a corridor along every track that reaches the MTC, with the
# momentum from the curvature and the iron range as a lower bound (see the
# algorithm's header for why).
muon = SNDMuonFinder("SNDMuonFinder")
muon.TrackCollections = ["GlobalTracks", "MTCTracks"]
muon.ClusterCollections = ["SiTargetLayerClusters", "SiPadLayerClusters",
                           "MTCSciFiLayerClusters", "MTCScintLayerClusters"]
muon.CompactFile = COMPACT
# Chosen on the 3x3 scan of phase 3.3 (2026-09-27). Efficiency and fakes move
# together and no point reaches both targets at once: 6 layers / 25 mm gives
# 0.905 efficiency with 13.7 % NC fakes, 10 layers / 10 mm gives 0.744 with
# 5.1 %. This is the middle of that curve. What limits it is not the cuts but
# how many MTC layers the tracking reconstructs -- a median of 8 at 2 GeV and
# 34 above 20 -- so buying both at once means improving the MTC tracking.
#
# Retuned on 2026-10-14 after the corridor learned the stereo term (U/V
# clusters compared at s = x -+ y tan(a)): the window no longer has to be
# wide to absorb the missing |y| tan(a), and a narrow one keeps pions out. A
# corridor that runs to the last MTC layer -- a muon leaving through the
# back -- needs only 6 layers. Efficiency on nu_mu CC 0.636 -> 0.647, NC
# fakes 0.076 -> 0.049, nu_e CC fakes 0.093 -> 0.069 (docs/snd_pfa_progress.md,
# "Muon efficiency study").
muon.MinMTCLayers = 8
muon.MinMTCLayersAtExit = 6
muon.CorridorHalfWidthMTCSciFi = 2.0
muon.OutputLevel = OUTPUT_LEVEL

# How the muon's own deposit leaves E_had. "trajectory" (default since
# 2026-10-14): the muon guns' mean deposit at the reconstructed p_mu is taken
# out plane by plane along the muon track, from whichever cluster holds it,
# and what a cluster cannot give comes off the event total -- unbiased, E_had
# in nu_mu CC on its ceiling. "trajectory-capped" stops at what each cluster
# holds (85 % of the muon taken), "corridor" is phase 4.1's rule (drop the
# corridor clusters, keep what they hold above one MIP), which left E_had
# 16 % high in nu_mu CC.
MUON_SUBTRACTION = os.environ.get("PFA_MUON_SUBTRACTION", "trajectory")

# 3D clusters of the hadronic system with CLUE3D (phase 4.3): the views of
# each layer are paired into (x, y) points and clustered by density across
# neighbouring layers, with one critical distance and density per detector.
hadclu = SNDHadronicClusterer("SNDHadronicClusterer")
# Along the trajectory the muon's clusters go into CLUE3D like any other and
# the PFO builder takes the muon's share back out of whichever 3D cluster
# holds them; with the corridor rule they stay out.
hadclu.ExcludeMuonCorridor = MUON_SUBTRACTION == "corridor"
hadclu.ClusterCollections = muon.ClusterCollections
hadclu.CompactFile = COMPACT
# Cluster direction: each fitted slope combined with a beam prior of the
# electrons' natural angular spread (0.07 rad per projection, the 68 % core of
# the true nu_e CC electron slopes), weighted by the slope's own uncertainty.
# It encodes the nu beam: PFA_AXIS_BEAM_PRIOR=0 for particle guns.
hadclu.AxisBeamPrior = float(os.environ.get("PFA_AXIS_BEAM_PRIOR", "0.07"))
# Algorithm=choose (classify, then choose): the EM / hadronic classifier, a
# logistic regression on the ShowerVariables (classify_study.py, round 4).
if os.environ.get("PFA_HADRONIC_ALGORITHM", "") == "choose":
    import json as _json
    _clf = _json.load(open(os.environ.get("PFA_CHOOSE_CLASSIFIER", str(
        Path(__file__).resolve().parents[2] / "Optimization" / "Analysis" / "pfa" / "clustering"
        / "classifier_em_hadron.json"))))
    hadclu.ChooseVariables = _clf["variables"]
    hadclu.ChooseMean = _clf["mean"]
    hadclu.ChooseScale = _clf["scale"]
    hadclu.ChooseCoef = _clf["coef"]
    hadclu.ChooseIntercept = _clf["intercept"]
hadclu.MTCStereoAngleDeg = geo.mtc_fiber_angle_deg
hadclu.CriticalDistance = [10.0, 15.0, 40.0]   # SiTarget, SiPad, MTC [mm]
hadclu.CriticalDensity = [0.02, 0.04, 0.2]     # [GeV]
# The critical distance is set in effective Moliere radii of each detector's
# stack (absorber and gaps, computed from the geometry: 28/14/22 mm on the
# baseline), overriding the mm above, so it follows the MOBO variants. Scan on
# 2026-10-21 (e-/gamma/pi+ guns + 2000 GENIE events): the mm values were
# 0.35/1.04/1.79 R_M and split a 5 GeV electron into 22 3D clusters
# (completeness 0.71); 1 R_M in the silicon gives 7 (0.92). The MTC keeps
# 1.8: its showers are mostly hadronic and a smaller value loses completeness
# in GENIE (0.73 at 0.7). GENIE purity/completeness 0.686/0.825 -> 0.681/0.838,
# E_nu unchanged. PFA_CLUE_DC_MOLIERE="k0,k1,k2" overrides.
hadclu.CriticalDistanceMoliere = [
    float(k) for k in os.environ.get("PFA_CLUE_DC_MOLIERE", "1.0,1.0,1.8").split(",")]
# PFA_HADRONIC_ALGORITHM=cone swaps CLUE3D for CyberPFA's cone linking on the
# same layer points, to compare the two (the plan's original phase 4.3). The
# cones open from the PFO builder's vertex, so VertexSeedMIP is the builder's.
# PFA_HADRONIC_ALGORITHM picks the 3D clustering (2026-10-23): cluemod
# (default, this CLUE3D), cybercluster (CyberPFA cone + AxisMerging), arbor, or
# k4clue (the official key4hep CLUE3D, run below on the same layer points).
hadclu.Algorithm = os.environ.get("PFA_HADRONIC_ALGORITHM", "cluemod")
hadclu.ConeMinRadiusMoliere = [1.0, 1.0, 1.8]   # cone floor, as CLUE's dc
hadclu.ConeAngle = float(os.environ.get("PFA_CONE_ANGLE", "0.3"))   # [rad]
hadclu.ConeMinRadius = [10.0, 15.0, 40.0]      # SiTarget, SiPad, MTC [mm]
hadclu.ConeMaxLayerSkip = 2
hadclu.ConeSeedMIP = float(os.environ.get("PFA_CONE_SEED_MIP", "0.0"))
hadclu.VertexSeedMIP = 2.0
hadclu.OutputLevel = OUTPUT_LEVEL

# k4CLUE needs its input as CalorimeterHits and runs as its own algorithm: a
# first SNDHadronicClusterer writes the layer points (in effective Moliere
# radii, the layer index scaled along the beam), ClueGaudiAlgorithmWrapper3D
# clusters them with one critical distance, and hadclu reads the clusters back.
k4clue_algs = []
if hadclu.Algorithm == "k4clue":
    # Configurables does not find k4CLUE's confdb in this stack; the module
    # does exist on PYTHONPATH.
    from k4clue.ClueGaudiAlgorithmWrapperConf import ClueGaudiAlgorithmWrapper3D
    points = SNDHadronicClusterer("SNDClusterPoints")
    points.Algorithm = "points"
    points.OutputCollection = "HadronicClustersNotUsed"
    for prop in ("ExcludeMuonCorridor", "ClusterCollections", "CompactFile",
                 "MTCStereoAngleDeg", "CriticalDistanceMoliere"):
        setattr(points, prop, getattr(hadclu, prop))
    points.OutputLevel = hadclu.OutputLevel
    points.PointHits = "SNDClusterPointHits"
    points.EmptyHits = "SNDClusterNoHits"
    clue = ClueGaudiAlgorithmWrapper3D("K4CLUE3D")
    # k4CLUE 01-01-00 (key4hep 2026-04-08) takes these as strings, 01-00-09
    # took lists.
    for _prop, _value in (("BarrelCaloHitsCollection", points.PointHits),
                          ("EndcapCaloHitsCollection", points.EmptyHits),
                          ("OutputClusters", "CLUEClusters"),
                          ("OutputClustersAsHits", "CLUEClustersAsHits")):
        try:
            setattr(clue, _prop, _value)
        except Exception:
            setattr(clue, _prop, [_value])
    clue.CriticalDistance = float(os.environ.get("PFA_K4CLUE_DC", "1.0"))
    clue.MinLocalDensity = float(os.environ.get("PFA_K4CLUE_RHOC", "0.04"))
    clue.FollowerDistance = clue.CriticalDistance
    clue.OutputLevel = hadclu.OutputLevel
    hadclu.K4ClueClusters = "CLUEClusters"
    k4clue_algs = [points, clue]

# How each 3D cluster starts (ClusterOnset): onset, stem, depth from the
# vertex, surroundings and the nearest track ending in front of it, in X0 /
# lambda_I / effective Moliere radii from the geometry. One ClusterOnsets entry
# per HadronicClusters entry; nothing downstream depends on it yet.
onset = SNDClusterOnsetFinder("SNDClusterOnsetFinder")
onset.ClusterCollections = muon.ClusterCollections
# Single-detector segments too: a charged hadron's track ends where it
# showers. On GENIE ref_a there are few of them (0.15 SiTarget, 0.2 SiPad,
# 0.035 MTC per event, 2026-10-22) -- the sequential tracker is built for the
# muon -- so track_dist_RM rarely fires for hadrons yet.
onset.TrackCollections = ["SiTargetTracks", "SiPadTracks", "MTCTracks",
                          "GlobalTracks"]
onset.CompactFile = COMPACT
onset.MTCStereoAngleDeg = geo.mtc_fiber_angle_deg
onset.VertexSeedMIP = hadclu.VertexSeedMIP
onset.OutputLevel = OUTPUT_LEVEL

# The event: the muon, a hadronic system made of every cluster less the
# muon's expected deposit, the vertex and E_nu. The summary numbers go to the PFASummary
# collection, in the order the PFASummaryNames metadata gives.
pfo = SNDPFOBuilder("SNDPFOBuilder")
pfo.ClusterCollections = muon.ClusterCollections
pfo.VertexTrackCollections = ["SiTargetTracks", "GlobalTracks"]
pfo.CompactFile = COMPACT
pfo.MTCStereoAngleDeg = geo.mtc_fiber_angle_deg
# e/h of the silicon, measured on the phase-1.4 guns with the scales above in
# place (slope e 1.000 / slope pi 0.930). The MTC needs none: GlobalScaleMTC
# was itself fitted on pions.
pfo.EoverHECAL = 1.07546
pfo.EoverHMTC = 1.0
# The tracker's SiTarget vertex where it has one (job4_tracking_seq with
# SND_SITARGET_VERTEX=1), the clusters' first layer otherwise.
pfo.VertexMode = "tracker" if _os.environ.get("SND_SITARGET_VERTEX") == "1" else "clusters"
pfo.VertexSeedMIP = hadclu.VertexSeedMIP
pfo.MuonSubtraction = MUON_SUBTRACTION
# E_had from the CLUE3D clusters is opt-in (PFA_HADRONIC_CLUSTERS=
# HadronicClusters); by default it stays the phase-4.1 sum over layer
# clusters, which measured better on 2000 GENIE events (phase 4.3,
# 2026-10-13): CLUE3D's outliers only remove energy, and in NC events the
# layer sum already sits on the ceiling.
pfo.HadronicClusters = os.environ.get("PFA_HADRONIC_CLUSTERS", "")
# The plan's 30 mm axis-to-vertex link keeps only 20 % of the 3D clusters'
# energy: a straight fit through a piece of a hadron shower in iron does not
# point back to the vertex that well (47 % within 100 mm, 82 % within 300 mm),
# and in a GENIE-only sample there is nothing else for it to reject. Off
# until a sample with backgrounds gives it something to do.
pfo.VertexLinkMM = 1e9
pfo.OutputLevel = OUTPUT_LEVEL

ApplicationMgr(
    EvtSel="NONE",
    EvtMax=-1,
    TopAlg=[builder] + clusterers + [truth, muon] + k4clue_algs + [hadclu, onset, pfo],
    ExtSvc=[],
    OutputLevel=OUTPUT_LEVEL,
)
