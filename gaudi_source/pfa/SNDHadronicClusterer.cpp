#include "Gaudi/Algorithm.h"
#include "GaudiKernel/MsgStream.h"
#include "k4FWCore/DataHandle.h"
#include "k4FWCore/MetadataUtils.h"
#include "podio/detail/OrderKey.h"
#include "edm4hep/CalorimeterHitCollection.h"
#include "edm4hep/ClusterCollection.h"
#include "edm4hep/ParticleIDCollection.h"
#include "edm4hep/TrackCollection.h"

#include "SNDArbor.h"
#include "SNDArborHits.h"
#include "SNDClue3D.h"
#include "SNDClusterVertex.h"
#include "SNDConeLinking.h"
#include "SNDMuonChoice.h"
#include "SNDNuClue.h"
#include "SNDLayerSequence.h"
#include "SNDSamplingWeights.h"
#include "SNDShowerShape.h"

#include "DD4hep/Detector.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <array>
#include <numeric>
#include <set>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// SNDHadronicClusterer — 3D clusters of the hadronic system, with CLUE3D or
// with cone linking.
//
// Four 3D algorithms on the same layer points, chosen with Algorithm, so they
// can be compared on the same events (2026-10-23):
//   cluemod      CLUE3D as written here (SNDClue3D.h; also "clue3d"), with
//                per-detector critical distances -- the default;
//   cybercluster CyberPFA's longitudinal cone linking (SNDConeLinking.h; also
//                "cone") followed by its AxisMerging;
//   arbor        Arbor's trees on the layer points (SNDArbor.h);
//   arborhits    Arbor on the hits, per view, the views then paired and the
//                detectors chained (SNDArborHits.h); its clusters also carry
//                their root and trunk, for ClusterOnset;
//   truth        the ceiling: every point goes to the MC particle that
//                dominates its hits (SNDTruthClusterer's TruthClusters), so
//                each particle is one cluster -- what a perfect clustering of
//                these points would give;
//   k4clue       the official key4hep CLUE3D (k4CLUE's
//                ClueGaudiAlgorithmWrapper3D). It runs as a separate
//                algorithm, so a first instance of this one with
//                Algorithm = "points" writes the layer points as
//                CalorimeterHits (transverse in effective Moliere radii,
//                longitudinal in K4ClueLayerScale per layer, the point's
//                index in the cellID), k4CLUE clusters them, and this
//                instance, rebuilding the same points, reads its clusters back.
// Two steps:
//
//   1. LAYER POINTS. CLUE3D wants (x, y) per point, and most SND layer
//      clusters measure one coordinate: the SiTarget reads X and Y on
//      separate planes, the MTC SciFi reads two stereo views. Within each
//      layer the views are paired, strongest first, when their energies agree
//      (|E1 - E2| / (E1 + E2) < MaxPairAsymmetry -- the two views sample the
//      same step of the shower, so a real pair carries the same energy). A U/V
//      pair gives (x, y) through the stereo angle exactly as
//      MTCSciFiMeasConverter combines them. SiPad pads and MTC tiles are 2D
//      already. A view left unpaired borrows the missing coordinate from the
//      energy barycentre of the other view in that layer, or of the event.
//
//   2. CLUE3D over the points (SNDClue3D.h), with per-detector critical
//      distances and densities; or the cone linking, whose cones open from
//      the interaction vertex. The vertex is SNDPFOBuilder's VertexMode
//      "clusters" one (SNDClusterVertex.h), found on every layer cluster,
//      the muon's included, as the PFO builder finds it; VertexSeedMIP has
//      to match the builder's. Without one, the cones open from the energy
//      barycentre of the event, just upstream of its first point.
//
// The input is every layer cluster except the event muon's corridor, chosen
// by the same rule the PFO builder uses (SNDMuonChoice.h). Corridors of the
// other candidates are pions crossing the MTC and are clustered like any
// other hadron. With ExcludeMuonCorridor = False the corridor goes in too:
// that is the setting for SNDPFOBuilder's MuonSubtraction = "trajectory",
// which takes the muon's expected deposit out of whichever cluster holds it
// instead of removing whole corridor clusters beforehand.
//
// Output: HadronicClusters, type 100 + k, with the layer clusters attached
// (addToClusters), energy, energy barycentre, and in shapeParameters
//   [0] number of layer points   [1] layers spanned
//   [2] first layer index        [3] last layer index
//   [4..6] axis direction (unit, DD4hep axes; (0,0,1) if one layer)
//   [7] density of the seed (CLUE3D; 0 for the cone)
//   [8] energy in the MTC [GeV]
//   [9...] the shower-shape variables of SNDShowerShape.h
// with every name in the metadata entry <OutputCollection>_shapeParameterNames.
// The axis is SNDShowerShape.h's fit on the hits, view by view (a straight
// energy-weighted fit through the points if that one cannot be made).
// ---------------------------------------------------------------------------

namespace {

// Identity of a podio object, for sets and maps. NOT (collectionID, index):
// a collection made earlier in the same job has no collectionID until it is
// written (every one reads 0xffffffff here), so that pair collides between
// collections -- index 3 of the SiTarget clusters is index 3 of the MTC ones.
// The address of the object's data is what podio's own operator< compares.
using Key = podio::detail::OrderKey;

template <typename T>
Key keyOf(const T& obj) {
  return podio::detail::getOrderKey(obj);
}

}  // namespace

class SNDHadronicClusterer : public Gaudi::Algorithm {
public:
  SNDHadronicClusterer(const std::string& name, ISvcLocator* svcLoc)
      : Gaudi::Algorithm(name, svcLoc) {}

  StatusCode initialize() override {
    StatusCode sc = Gaudi::Algorithm::initialize();
    if (sc.isFailure()) return sc;

    for (const auto& c : m_clusterCollections.value())
      m_clusterHandles.push_back(
          std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
              c, Gaudi::DataHandle::Reader, this));
    if (m_clusterHandles.empty()) {
      error() << "[SNDHadronicClusterer] ClusterCollections must be set."
              << endmsg;
      return StatusCode::FAILURE;
    }
    if (m_trackAnchor.value() || m_trail.value() == "tracks")
      for (const auto& c : m_trackAnchorColls.value())
        m_trackHandles.push_back(std::make_unique<DataHandle<edm4hep::TrackCollection>>(
            c, Gaudi::DataHandle::Reader, this));
    m_inMuonPID = std::make_unique<DataHandle<edm4hep::ParticleIDCollection>>(
        m_muonPID.value(), Gaudi::DataHandle::Reader, this);
    m_out = std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
        m_outputCollection.value(), Gaudi::DataHandle::Writer, this);

    if (m_dc.value().size() != 3 || m_rhoc.value().size() != 3) {
      error() << "[SNDHadronicClusterer] CriticalDistance and CriticalDensity "
                 "need one value per detector (SiTarget, SiPad, MTC)." << endmsg;
      return StatusCode::FAILURE;
    }
    for (int d = 0; d < 3; ++d) {
      m_par.dc[d] = m_dc.value()[d];
      m_par.rhoc[d] = m_rhoc.value()[d];
    }
    m_par.densityLayers = m_densityLayers.value();
    m_par.nearestHigherLayers = m_nearestHigherLayers.value();
    m_par.outlierDeltaFactor = m_outlierDeltaFactor.value();
    m_tanStereo = std::tan(m_mtcStereoDeg.value() * M_PI / 180.0);

    {
      const auto& a = m_algorithm.value();
      if (a == "clue3d" || a == "cluemod") m_alg = Alg::ClueMod;
      else if (a == "cone" || a == "cybercluster") m_alg = Alg::CyberCluster;
      else if (a == "cyberclustermod") { m_alg = Alg::CyberCluster; m_coneMod = true; }
      else if (a == "arbor") m_alg = Alg::Arbor;
      else if (a == "arborhits") m_alg = Alg::ArborHits;
      else if (a == "k4clue") m_alg = Alg::K4Clue;
      else if (a == "points") m_alg = Alg::Points;
      else if (a == "truth") m_alg = Alg::Truth;
      else if (a == "nuclue") m_alg = Alg::NuClue;
      else if (a == "hybrid") m_alg = Alg::Hybrid;
      else if (a == "choose") m_alg = Alg::Choose;
      else {
        error() << "[SNDHadronicClusterer] Algorithm must be cluemod (clue3d), "
                   "cybercluster (cone), cyberclustermod, nuclue, arbor, arborhits, k4clue, truth or points, "
                   "not '" << a
                << "'" << endmsg;
        return StatusCode::FAILURE;
      }
    }
    m_cone = m_alg == Alg::CyberCluster;
    if (m_alg == Alg::Hybrid || m_alg == Alg::Choose) {
      auto parse = [&](const std::string& a, Alg& out) {
        if (a == "cluemod" || a == "clue3d") out = Alg::ClueMod;
        else if (a == "nuclue") out = Alg::NuClue;
        else if (a == "cybercluster" || a == "cone") out = Alg::CyberCluster;
        else if (a == "cyberclustermod") { out = Alg::CyberCluster; m_coneMod = true; }
        else if (a == "arbor") out = Alg::Arbor;
        else return false;
        return true;
      };
      const bool ch = m_alg == Alg::Choose;
      if (!parse(ch ? m_chAName.value() : m_hybAName.value(), ch ? m_chA : m_hybA) ||
          !parse(ch ? m_chBName.value() : m_hybBName.value(), ch ? m_chB : m_hybB)) {
        error() << "[SNDHadronicClusterer] Hybrid algorithms must be cluemod, nuclue, "
                   "cybercluster, cyberclustermod or arbor (point algorithms), not '"
                << m_hybAName.value() << "' / '" << m_hybBName.value() << "'" << endmsg;
        return StatusCode::FAILURE;
      }
      if (ch) {
        const auto& nm = snd::shape::names();
        const auto& vars = m_chVars.value();
        if (vars.empty() || m_chMean.value().size() != vars.size() ||
            m_chScale.value().size() != vars.size() || m_chCoef.value().size() != vars.size()) {
          error() << "[SNDHadronicClusterer] Choose needs ChooseVariables, ChooseMean, "
                     "ChooseScale and ChooseCoef of the same (nonzero) size" << endmsg;
          return StatusCode::FAILURE;
        }
        for (const auto& v : vars) {
          auto it = std::find(nm.begin(), nm.end(), v);
          if (it == nm.end()) {
            error() << "[SNDHadronicClusterer] unknown shower variable '" << v << "'" << endmsg;
            return StatusCode::FAILURE;
          }
          m_chIndex.push_back(static_cast<int>(it - nm.begin()));
        }
        info() << "[SNDHadronicClusterer] Choose: electromagnetic regions from "
               << m_chAName.value() << ", hadronic from " << m_chBName.value()
               << " (logistic regression on " << vars.size() << " shower variables, P(EM) > "
               << m_chThreshold.value() << ")" << endmsg;
      } else
      info() << "[SNDHadronicClusterer] Hybrid: EM-like clusters of " << m_hybAName.value()
             << " (transverse RMS < " << m_hybEmRms.value() << " R_M,eff, >= "
             << m_hybMinMipPerLayer.value() << " MIP/layer, >= " << m_hybMinLayers.value()
             << " layers), the rest by " << m_hybBName.value() << endmsg;
    }
    if (m_alg == Alg::Points) {
      m_outPoints = std::make_unique<DataHandle<edm4hep::CalorimeterHitCollection>>(
          m_pointHits.value(), Gaudi::DataHandle::Writer, this);
      m_outEmpty = std::make_unique<DataHandle<edm4hep::CalorimeterHitCollection>>(
          m_emptyHits.value(), Gaudi::DataHandle::Writer, this);
      // k4CLUE decodes layer and side from the cellID; point is ours.
      k4FWCore::putParameter(m_pointHits.value() + "__CellIDEncoding",
                             std::string("layer:0:16,side:16:2,point:18:24"), this);
      k4FWCore::putParameter(m_emptyHits.value() + "__CellIDEncoding",
                             std::string("layer:0:16,side:16:2,point:18:24"), this);
      // k4CLUE (01-00-09, 01-01-00) reads the encoding under CLD's barrel collection name,
      // whatever its input is called.
      if (!m_k4ClueEncodingKey.value().empty())
        k4FWCore::putParameter(m_k4ClueEncodingKey.value() + "__CellIDEncoding",
                               std::string("layer:0:16,side:16:2,point:18:24"),
                               this);
    }
    if (m_alg == Alg::Truth || m_pairing.value() == "truth" || m_trail.value() == "truth")
      m_inTruth = std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
          m_truthClusters.value(), Gaudi::DataHandle::Reader, this);
    if (m_alg == Alg::K4Clue)
      m_inK4Clue = std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
          m_k4ClueClusters.value(), Gaudi::DataHandle::Reader, this);
    if (m_coneMinRadius.value().size() != 3) {
      error() << "[SNDHadronicClusterer] ConeMinRadius needs one value per "
                 "detector (SiTarget, SiPad, MTC)." << endmsg;
      return StatusCode::FAILURE;
    }
    m_conePar.coneAngle = m_coneAngle.value();
    for (int d = 0; d < 3; ++d) m_conePar.minRadius[d] = m_coneMinRadius.value()[d];
    m_conePar.maxLayerSkip = m_coneMaxLayerSkip.value();
    m_conePar.seedMip = m_coneSeedMip.value();
    m_conePar.axisMode = m_coneAxisMode.value() >= 0 ? m_coneAxisMode.value()
                                                     : (m_coneMod ? 2 : 0);

    if (StatusCode gsc = loadLayerSequence(); gsc.isFailure()) return gsc;

    // Distances in Moliere radii of each detector's stack, if asked for: the
    // transverse size of a shower is set by the absorber AND the gaps between
    // layers, which the MOBO search changes, so a scale in mm would only suit
    // the geometry it was chosen on.
    {
      std::vector<std::string> names = {
          "n_points", "n_layers", "first_layer", "last_layer", "axis_x",
          "axis_y", "axis_z", "seed_density", "energy_mtc"};
      for (const auto& n : snd::shape::names()) names.push_back(n);
      // Algorithm = arborhits only (NaN otherwise): where the cluster's
      // shower starts and its initial direction, from Arbor's trees.
      for (const char* n : {"arbor_root_z", "arbor_root_x", "arbor_root_y",
                            "arbor_trunk_tx", "arbor_trunk_ty"})
        names.push_back(n);
      k4FWCore::putParameter(m_outputCollection.value() + "_shapeParameterNames",
                             names, this);
    }
    if (m_readouts.value().size() != 3) {
      error() << "[SNDHadronicClusterer] Readouts needs one name per detector "
                 "(SiTarget, SiPad, MTC)." << endmsg;
      return StatusCode::FAILURE;
    }
    m_cells = std::make_unique<snd::CellSizes>(std::array<std::string, 3>{
        m_readouts.value()[0], m_readouts.value()[1], m_readouts.value()[2]});

    const auto rm = snd::detectorMoliereMm(snd::collectSensitivePlanes());
    for (const auto& [det, r] : rm)
      if (det >= 0 && det < 3) m_rmEff[det] = r;
    info() << "[SNDHadronicClusterer] effective Moliere radius (SiTarget, "
              "SiPad, MTC) = (" << m_rmEff[0] << ", " << m_rmEff[1] << ", "
           << m_rmEff[2] << ") mm" << endmsg;
    auto inMoliere = [&](const std::vector<double>& k, const char* what,
                         auto&& set) -> StatusCode {
      if (k.empty()) return StatusCode::SUCCESS;
      if (k.size() != 3) {
        error() << "[SNDHadronicClusterer] " << what << " needs one value per "
                   "detector (SiTarget, SiPad, MTC)." << endmsg;
        return StatusCode::FAILURE;
      }
      for (int d = 0; d < 3; ++d) {
        if (m_rmEff[d] <= 0.0) {
          error() << "[SNDHadronicClusterer] no Moliere radius for detector "
                  << d << endmsg;
          return StatusCode::FAILURE;
        }
        set(d, k[d] * m_rmEff[d]);
      }
      return StatusCode::SUCCESS;
    };
    if (StatusCode msc = inMoliere(m_dcMoliere.value(), "CriticalDistanceMoliere",
                                   [&](int d, double v) { m_par.dc[d] = v; });
        msc.isFailure())
      return msc;
    if (StatusCode msc = inMoliere(m_coneMinMoliere.value(), "ConeMinRadiusMoliere",
                                   [&](int d, double v) { m_conePar.minRadius[d] = v; });
        msc.isFailure())
      return msc;
    m_mergePar.angle = m_mergeAngle.value();
    m_mergePar.maxLayerSkip = m_coneMaxLayerSkip.value();
    if (StatusCode msc = inMoliere(m_mergeMoliere.value(), "MergeRadiusMoliere",
                                   [&](int d, double v) { m_mergePar.radius[d] = v; });
        msc.isFailure())
      return msc;
    if (m_nuRhoc.value().size() != 3) {
      error() << "[SNDHadronicClusterer] NuClueCriticalDensity needs one value "
                 "per detector (SiTarget, SiPad, MTC)." << endmsg;
      return StatusCode::FAILURE;
    }
    for (int d = 0; d < 3; ++d) {
      m_nuPar.rm[d] = m_rmEff[d] > 0.0 ? m_rmEff[d] : 1.0;
      m_nuPar.rhoc[d] = m_nuRhoc.value()[d];
    }
    m_nuPar.depthScale = m_nuDepthScale.value();
    m_nuPar.dc = m_nuDc.value();
    m_nuPar.dm = m_nuDm.value();
    m_nuPar.mergeAngle = m_nuMergeAngle.value();
    m_nuPar.mergeRay = m_nuMergeRay.value();
    m_nuPar.haloDistance = m_nuHalo.value();
    m_nuPar.depthGap = m_nuDepthGap.value();
    m_nuPar.depthStepScale = m_nuDepthStepScale.value();
    m_nuPar.axisRadius = m_nuAxisRadius.value();
    m_nuPar.axisCone = m_nuAxisCone.value();
    m_nuPar.axisMinDepth = m_nuAxisMinDepth.value();
    m_nuPar.axisVertexVeto = m_nuAxisVeto.value();
    m_nuPar.axisVetoRadius = m_nuAxisVetoRadius.value();
    m_chNuParB = m_nuPar;
    if (m_chBAxisRadius.value() >= 0.0) m_chNuParB.axisRadius = m_chBAxisRadius.value();
    if (m_chBAxisCone.value() >= 0.0) m_chNuParB.axisCone = m_chBAxisCone.value();
    m_nuPar.weakFollow = m_nuWeak.value();
    m_nuPar.trailRule = m_nuTrailRule.value();
    m_nuPar.weakSeed = m_nuWeakSeed.value();
    m_arborPar.depthX0 = m_arborDepthX0.value();
    m_arborPar.minPoints = m_arborMinPoints.value();
    if (StatusCode msc = inMoliere(m_arborMoliere.value(), "ArborRadiusMoliere",
                                   [&](int d, double v) { m_arborPar.radius[d] = v; });
        msc.isFailure())
      return msc;

    if (m_cone)
      info() << "[SNDHadronicClusterer] CyberCluster" << (m_coneMod ? "Mod" : "")
             << ": axis mode=" << m_conePar.axisMode << " cone angle="
             << m_conePar.coneAngle << " rad minRadius=("
             << m_conePar.minRadius[0] << "," << m_conePar.minRadius[1] << ","
             << m_conePar.minRadius[2] << ") mm maxLayerSkip="
             << m_conePar.maxLayerSkip << " seedMIP=" << m_conePar.seedMip
             << "; AxisMerging " << (m_axisMerging.value() ? "on" : "off")
             << " angle=" << m_mergePar.angle << " radius=("
             << m_mergePar.radius[0] << "," << m_mergePar.radius[1] << ","
             << m_mergePar.radius[2] << ") mm; " << m_layerIndex.size()
             << " layers" << endmsg;
    else if (m_alg == Alg::Arbor)
      info() << "[SNDHadronicClusterer] Arbor: depth window=" << m_arborPar.depthX0
             << " X0"
             << " radius=(" << m_arborPar.radius[0] << ","
             << m_arborPar.radius[1] << "," << m_arborPar.radius[2]
             << ") mm minPoints=" << m_arborPar.minPoints << endmsg;
    else if (m_alg == Alg::NuClue)
      info() << "[SNDHadronicClusterer] NuCLUE: dc=" << m_nuPar.dc
             << " dm=" << m_nuPar.dm << " (R_M,eff transverse, "
             << m_nuPar.depthScale << " X0 in depth, gap " << m_nuPar.depthGap
             << " steps) rhoc=(" << m_nuPar.rhoc[0]
             << "," << m_nuPar.rhoc[1] << "," << m_nuPar.rhoc[2]
             << ") GeV; vertex merge angle=" << m_nuPar.mergeAngle
             << " rad ray=" << m_nuPar.mergeRay << " R_M; halo="
             << m_nuPar.haloDistance << endmsg;
    else if (m_alg == Alg::K4Clue || m_alg == Alg::Points)
      info() << "[SNDHadronicClusterer] "
             << (m_alg == Alg::Points ? "writing the layer points as "
                                      : "reading k4CLUE's ")
             << (m_alg == Alg::Points ? m_pointHits.value()
                                      : m_k4ClueClusters.value())
             << " (layer scale " << m_k4ClueLayerScale.value() << ")" << endmsg;
    else
      info() << "[SNDHadronicClusterer] CLUE3D dc=(" << m_par.dc[0] << ","
             << m_par.dc[1] << "," << m_par.dc[2] << ") mm rhoc=("
             << m_par.rhoc[0] << "," << m_par.rhoc[1] << "," << m_par.rhoc[2]
             << ") GeV densityLayers=" << m_par.densityLayers
             << " nearestHigherLayers=" << m_par.nearestHigherLayers
             << "; " << m_layerIndex.size() << " layers" << endmsg;
    return sc;
  }

  // Same beam-ordered sequence as SNDPFOBuilder: a layer window has to count
  // the empty layers too.
  StatusCode loadLayerSequence() {
    auto& detector = dd4hep::Detector::getInstance();
    if (detector.state() != dd4hep::Detector::READY) {
      if (m_compactFile.value().empty()) {
        error() << "[SNDHadronicClusterer] no geometry loaded and CompactFile "
                   "empty." << endmsg;
        return StatusCode::FAILURE;
      }
      detector.fromXML(m_compactFile.value());
    }
    const auto ls = snd::buildLayerSequence();
    m_layerSeq = ls.seq;
    m_layerIndex = ls.index;
    m_depthX0 = ls.depthX0;
    m_depthLambda = ls.depthLambda;
    return m_layerIndex.empty() ? StatusCode::FAILURE : StatusCode::SUCCESS;
  }

  StatusCode execute(const EventContext&) const override {
    auto out = std::make_unique<edm4hep::ClusterCollection>();

    // The muon's corridor stays out, unless the PFO builder subtracts the
    // muon along its trajectory instead.
    std::set<Key> corridor;
    edm4hep::ParticleID mpid;
    if (m_excludeCorridor.value() &&
        snd::chooseMuon(m_inMuonPID->get(), &mpid))
      for (const auto& cl : mpid.getParticle().getClusters())
        corridor.insert(keyOf(cl));

    struct Clu {
      edm4hep::Cluster cluster;
      int det, view, layer;
      double z, mips;
    };
    std::map<std::pair<int, int>, std::vector<Clu>> byLayer;
    std::vector<Clu> all;   // the corridor's too, for the vertex
    double ex = 0.0, wx = 0.0, ey = 0.0, wy = 0.0;
    for (const auto& handle : m_clusterHandles) {
      const auto* coll = handle->get();
      if (!coll) continue;
      for (const auto& cl : *coll) {
        const auto sp = cl.getShapeParameters();
        if (sp.size() < 4) continue;
        Clu c{cl, cl.getType() / 10, cl.getType() % 10,
              static_cast<int>(sp[0]), sp[3], sp.size() > 4 ? sp[4] : 0.0};
        all.push_back(c);
        if (corridor.count(keyOf(cl))) continue;
        byLayer[{c.det, c.layer}].push_back(c);
        const double e = cl.getEnergy();
        const auto& p = cl.getPosition();
        if (!(c.det == 0 && c.view == 1)) { ex += e * p.x; wx += e; }
        if ((c.det == 0 && c.view == 1) || c.view == 2) { ey += e * p.y; wy += e; }
      }
    }
    const double evX = wx > 0.0 ? ex / wx : 0.0;
    const double evY = wy > 0.0 ? ey / wy : 0.0;

    // Truth owner of every hit, for the oracle pairing (PointPairing = truth).
    const bool truthPairing = m_pairing.value() == "truth";
    std::map<Key, int> hitOwner;
    if (truthPairing || m_trail.value() == "truth")
      if (const auto* tc = m_inTruth->get())
        for (const auto& c : *tc) {
          const auto sp = c.getShapeParameters();
          if (sp.empty()) continue;
          for (const auto& h : c.getHits()) hitOwner[keyOf(h)] = static_cast<int>(sp[0]);
        }
    auto dominantOf = [&](const edm4hep::Cluster& cl) {
      std::map<int, double> e;
      for (const auto& h : cl.getHits()) {
        auto it = hitOwner.find(keyOf(h));
        if (it != hitOwner.end()) e[it->second] += h.getEnergy();
      }
      if (e.empty()) return -1;
      return std::max_element(e.begin(), e.end(), [](const auto& a, const auto& b) {
        return a.second < b.second; })->first;
    };

    // --- 1. layer points ----------------------------------------------------
    std::vector<snd::clue::Point> pts;
    std::vector<std::vector<edm4hep::Cluster>> members;
    std::vector<double> ptZ, ptMips;
    // A WEAK point does not measure where it is: a view left unpaired (its
    // other coordinate is filled in from the layer or the event) or a cell
    // wider than the stack's Moliere radius. NuCLUE lets it follow, never lead.
    std::vector<bool> ptWeak;
    auto coarse = [&](const Clu& c) {
      const auto hits = c.cluster.getHits();
      if (hits.empty()) return false;
      const auto [px, py] = m_cells->of(c.det, c.view, hits[0].getCellID());
      return std::max(px, py) > m_rmEff[c.det];
    };
    for (auto& [key, clus] : byLayer) {
      const auto [det, layer] = key;
      auto lit = m_layerIndex.find(key);
      if (lit == m_layerIndex.end()) continue;
      const int li = lit->second;

      std::vector<const Clu*> v0, v1;
      for (const auto& c : clus) {
        if (c.view == 2) {
          const auto& p = c.cluster.getPosition();
          pts.push_back({p.x, p.y, li, det, c.cluster.getEnergy()});
          members.push_back({c.cluster});
          ptZ.push_back(c.z);
          ptMips.push_back(c.mips);
          ptWeak.push_back(coarse(c));
        } else {
          (c.view == 0 ? v0 : v1).push_back(&c);
        }
      }
      if (v0.empty() && v1.empty()) continue;

      auto byE = [](const Clu* a, const Clu* b) {
        return a->cluster.getEnergy() > b->cluster.getEnergy();
      };
      std::sort(v0.begin(), v0.end(), byE);
      std::sort(v1.begin(), v1.end(), byE);

      // Barycentre of each view in this layer, for the unpaired ones.
      auto bary = [](const std::vector<const Clu*>& v) {
        double s = 0.0, w = 0.0;
        for (const auto* c : v) {
          s += c->cluster.getEnergy() * c->cluster.getPosition().x;
          w += c->cluster.getEnergy();
        }
        return w > 0.0 ? s / w : 0.0;
      };
      auto baryY = [](const std::vector<const Clu*>& v) {
        double s = 0.0, w = 0.0;
        for (const auto* c : v) {
          s += c->cluster.getEnergy() * c->cluster.getPosition().y;
          w += c->cluster.getEnergy();
        }
        return w > 0.0 ? s / w : 0.0;
      };

      // Coordinate a view measures: SiTarget X -> x, SiTarget Y -> y, MTC
      // U/V -> the stereo coordinate s, stored in the position's x.
      // PointPairing = truth (an oracle, to measure what the pairing costs):
      // a view pairs with the other view's cluster of the same dominant MC
      // particle; the energy criterion only when there is none.
      std::vector<bool> used1(v1.size(), false);
      for (const auto* a : v0) {
        const double ea = a->cluster.getEnergy();
        int bestJ = -1;
        double bestAsym = m_maxPairAsym.value();
        const int pa = truthPairing ? dominantOf(a->cluster) : -1;
        if (pa >= 0) {
          double bestE = 0.0;
          for (std::size_t j = 0; j < v1.size(); ++j)
            if (!used1[j] && dominantOf(v1[j]->cluster) == pa &&
                v1[j]->cluster.getEnergy() > bestE) {
              bestE = v1[j]->cluster.getEnergy(); bestJ = static_cast<int>(j);
            }
        }
        if (bestJ < 0)
          for (std::size_t j = 0; j < v1.size(); ++j) {
            if (used1[j]) continue;
            const double eb = v1[j]->cluster.getEnergy();
            const double asym = std::abs(ea - eb) / (ea + eb);
            if (asym < bestAsym) { bestAsym = asym; bestJ = static_cast<int>(j); }
          }
        double x, y;
        std::vector<edm4hep::Cluster> mem{a->cluster};
        double e = ea, z = a->z, mips = a->mips;
        if (bestJ >= 0) {
          const auto* b = v1[bestJ];
          used1[bestJ] = true;
          mem.push_back(b->cluster);
          e += b->cluster.getEnergy();
          z = 0.5 * (a->z + b->z);
          mips += b->mips;
          xyOf(det, a, b, &x, &y);
        } else {
          xyOf<Clu>(det, a, nullptr, &x, &y);
          if (det == 0) y = v1.empty() ? evY : baryY(v1);
          else y = evY;
        }
        pts.push_back({x, y, li, det, e});
        members.push_back(mem);
        ptZ.push_back(z);
        ptMips.push_back(mips);
        ptWeak.push_back(bestJ < 0 || coarse(*a) || (bestJ >= 0 && coarse(*v1[bestJ])));
      }
      for (std::size_t j = 0; j < v1.size(); ++j) {
        if (used1[j]) continue;
        const auto* b = v1[j];
        double x, y;
        if (det == 0) {
          y = b->cluster.getPosition().y;
          x = v0.empty() ? evX : bary(v0);
        } else {
          x = b->cluster.getPosition().x;
          y = evY;
        }
        pts.push_back({x, y, li, det, b->cluster.getEnergy()});
        members.push_back({b->cluster});
        ptZ.push_back(b->z);
        ptMips.push_back(b->mips);
        ptWeak.push_back(true);
      }
    }

    // A point-based 3D algorithm on a subset `sub` of the points; lab gets
    // one label per point (-1 outside `sub` or for outliers), rho the seed
    // density of each cluster. Returns the number of clusters.
    auto pointAlg = [&](Alg a, const std::vector<int>& sub, std::vector<int>& lab,
                        std::vector<double>& rho,
                        const snd::nuclue::Params* nuOver = nullptr) -> int {
      const snd::nuclue::Params& nuP = nuOver ? *nuOver : m_nuPar;
      lab.assign(pts.size(), -1);
      rho.clear();
      int n = 0;
      const int ns = static_cast<int>(sub.size());
      if (a == Alg::Arbor) {
        std::vector<snd::arbor::Point> apts;
        for (int i : sub)
          apts.push_back({pts[i].x, pts[i].y, ptZ[i], pts[i].layer, pts[i].det,
                          pts[i].energy,
                          pts[i].layer < static_cast<int>(m_depthX0.size())
                              ? m_depthX0[pts[i].layer] : 0.0});
        const auto res = snd::arbor::run(apts, m_arborPar);
        for (int k = 0; k < ns; ++k) lab[sub[k]] = res.cluster[k];
        n = res.nClusters;
        rho.assign(n, 0.0);
      } else if (a == Alg::NuClue) {
        std::vector<snd::nuclue::Point> npts;
        for (int i : sub) {
          const int l = pts[i].layer;
          const bool in = l < static_cast<int>(m_depthX0.size());
          npts.push_back({pts[i].x, pts[i].y, ptZ[i], in ? m_depthX0[l] : 0.0,
                          in && l > 0 ? m_depthX0[l] - m_depthX0[l - 1] : 0.0,
                          l, pts[i].det, pts[i].energy,
                          m_nuPar.weakFollow && ptWeak[i],
                          ptMips[i] / std::max<std::size_t>(1, members[i].size()) <= m_trailMaxMip.value()});
          m_nuWeakCount += m_nuPar.weakFollow && ptWeak[i];
        }
        snd::Vtx v;
        if (nuP.mergeAngle > 0.0 || (nuP.axisVertexVeto && nuP.axisRadius > 0.0))
          v = snd::vertexFromClusters(all, m_layerSeq, m_layerIndex,
                                      m_vertexSeedMip.value(), m_tanStereo);
        // granularity floor: a stack's transverse scale is never below
        // NuClueGranularityScale x its coarsest cell (DD4hep segmentation)
        snd::nuclue::Params P = nuP;
        if (m_nuGran.value() > 0.0)
          for (const auto& [dv, sz] : m_cells->known())
            if (dv.first >= 0 && dv.first < 3)
              P.rm[dv.first] = std::max(P.rm[dv.first],
                                        m_nuGran.value() * std::max(sz.first, sz.second));
        const auto res = snd::nuclue::run(npts, P, v.ok, v.x, v.y, v.z);
        n = res.nClusters;
        m_nuMergedCount += res.nMerged;
        m_nuHaloCount += res.nHalo;
        m_nuAxisCount += res.nAxisMerged;
        m_nuAxisVetoCount += res.nAxisVetoed;
        rho.assign(n, 0.0);
        for (int k = 0; k < ns; ++k) {
          lab[sub[k]] = res.cluster[k];
          if (res.isSeed[k] && res.cluster[k] >= 0)
            rho[res.cluster[k]] = std::max(rho[res.cluster[k]], res.rho[k]);
        }
      } else if (a == Alg::CyberCluster) {
        snd::Vtx v = snd::vertexFromClusters(all, m_layerSeq, m_layerIndex,
                                             m_vertexSeedMip.value(),
                                             m_tanStereo);
        if (!v.ok) {
          ++m_nNoVertex;
          v.x = evX; v.y = evY;
          v.z = ptZ.empty() ? 0.0
                            : *std::min_element(ptZ.begin(), ptZ.end()) - 1.0;
        }
        std::vector<snd::cone::Point> cpts;
        for (int i : sub)
          cpts.push_back({pts[i].x, pts[i].y, ptZ[i], pts[i].layer, pts[i].det,
                          pts[i].energy, ptMips[i]});
        auto res = snd::cone::run(cpts, v.x, v.y, v.z, m_conePar);
        if (m_axisMerging.value()) snd::cone::mergeAxes(cpts, res, m_mergePar);
        for (int k = 0; k < ns; ++k) lab[sub[k]] = res.cluster[k];
        n = res.nClusters;
        rho.assign(n, 0.0);
      } else {   // ClueMod
        std::vector<snd::clue::Point> cpts;
        for (int i : sub) cpts.push_back(pts[i]);
        const auto res = snd::clue::run(cpts, m_par);
        n = res.nClusters;
        rho.assign(n, 0.0);
        for (int k = 0; k < ns; ++k) {
          lab[sub[k]] = res.cluster[k];
          if (res.isSeed[k] && res.cluster[k] >= 0) rho[res.cluster[k]] = res.rho[k];
        }
      }
      return n;
    };

    // ShowerVariables of a group of points (SNDShowerShape.h), the same the
    // output clusters carry, on an axis fitted to the group.
    auto shapeOf = [&](const std::vector<int>& idx) {
      double e = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
      std::set<int> lay;
      for (int i : idx) {
        const double w = pts[i].energy;
        e += w; sx += w * pts[i].x; sy += w * pts[i].y; sz += w * ptZ[i];
        lay.insert(pts[i].layer);
      }
      const double cx = e > 0 ? sx / e : 0.0, cy = e > 0 ? sy / e : 0.0, cz = e > 0 ? sz / e : 0.0;
      double tx = 0.0, ty = 0.0;
      if (lay.size() >= 2) {
        double szz = 0.0, szx = 0.0, szy = 0.0;
        for (int i : idx) {
          const double w = pts[i].energy, u = ptZ[i] - cz;
          szz += w * u * u; szx += w * u * (pts[i].x - cx); szy += w * u * (pts[i].y - cy);
        }
        if (szz > 0.0) { tx = szx / szz; ty = szy / szz; }
      }
      std::vector<snd::shape::Hit> sh;
      for (int i : idx)
        for (const auto& m : members[i]) {
          const auto msp = m.getShapeParameters();
          if (msp.empty()) continue;
          const int det = m.getType() / 10, view = m.getType() % 10;
          auto lit = m_layerIndex.find({det, static_cast<int>(msp[0])});
          if (lit == m_layerIndex.end()) continue;
          for (const auto& h : m.getHits()) {
            const auto [px, py] = m_cells->of(det, view, h.getCellID());
            const auto& hp = h.getPosition();
            sh.push_back({det, view, lit->second, hp.x, hp.y, hp.z,
                          h.getEnergy(), h.getEnergyError(), px, py});
          }
        }
      snd::shape::Axis seed;
      seed.z0 = cz; seed.x0 = cx; seed.y0 = cy; seed.tx = tx; seed.ty = ty;
      const std::array<double, 3> rmEff{m_rmEff[0], m_rmEff[1], m_rmEff[2]};
      const auto axis = snd::shape::fitAxis(sh, seed, rmEff, m_tanStereo);
      return snd::shape::compute(sh, axis.ok ? axis : seed, m_depthX0, m_depthLambda,
                                 rmEff, m_tanStereo);
    };
    // Logistic regression on those variables (classify_study.py writes the
    // coefficients): the probability that a shower is electromagnetic.
    auto emProbability = [&](const std::vector<double>& v) {
      double z = m_chIntercept.value();
      for (std::size_t k = 0; k < m_chIndex.size(); ++k) {
        const int j = m_chIndex[k];
        const double x = j < static_cast<int>(v.size()) && std::isfinite(v[j]) ? v[j] : 0.0;
        z += m_chCoef.value()[k] * (x - m_chMean.value()[k]) / m_chScale.value()[k];
      }
      return 1.0 / (1.0 + std::exp(-z));
    };

    // Does a group of points look like an electromagnetic shower? Compact
    // around its own axis (energy-weighted transverse RMS below HybridEMRMS
    // effective Moliere radii of its dominant detector), dense (at least
    // HybridEMMinMIPPerLayer MIPs per layer: not a minimum-ionising track)
    // and long enough to tell (HybridEMMinLayers layers).
    auto emLike = [&](const std::vector<int>& idx) {
      std::set<int> lay;
      double e = 0.0, mips = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
      std::array<double, 3> edet{0.0, 0.0, 0.0};
      for (int i : idx) {
        const double w = pts[i].energy;
        lay.insert(pts[i].layer);
        e += w; mips += ptMips[i];
        sx += w * pts[i].x; sy += w * pts[i].y; sz += w * ptZ[i];
        edet[pts[i].det] += w;
      }
      if (e <= 0.0 || static_cast<int>(lay.size()) < m_hybMinLayers.value()) return false;
      if (mips / lay.size() < m_hybMinMipPerLayer.value()) return false;
      const double cx = sx / e, cy = sy / e, cz = sz / e;
      double szz = 0.0, szx = 0.0, szy = 0.0;
      for (int i : idx) {
        const double w = pts[i].energy, u = ptZ[i] - cz;
        szz += w * u * u; szx += w * u * (pts[i].x - cx); szy += w * u * (pts[i].y - cy);
      }
      const double tx = szz > 0.0 ? szx / szz : 0.0, ty = szz > 0.0 ? szy / szz : 0.0;
      double r2 = 0.0;
      for (int i : idx) {
        const double u = ptZ[i] - cz;
        const double dx = pts[i].x - cx - tx * u, dy = pts[i].y - cy - ty * u;
        r2 += pts[i].energy * (dx * dx + dy * dy);
      }
      const int d = static_cast<int>(std::max_element(edet.begin(), edet.end()) - edet.begin());
      const double rm = m_rmEff[d] > 0.0 ? m_rmEff[d] : 1.0;
      return std::sqrt(r2 / e) / rm < m_hybEmRms.value();
    };

    // --- 2. the 3D algorithm -----------------------------------------------
    std::vector<int> label;
    int nClusters = 0;
    std::vector<double> seedRho;
    std::vector<snd::arborhits::Root> arborRoots;   // arborhits only
    if (m_alg == Alg::Points) {
      // The points for k4CLUE, and nothing else: transverse coordinates in
      // effective Moliere radii of each point's detector, the layer index
      // scaled to K4ClueLayerScale along the beam, so a single critical
      // distance means the same in every detector.
      auto hits = std::make_unique<edm4hep::CalorimeterHitCollection>();
      for (std::size_t i = 0; i < pts.size(); ++i) {
        auto h = hits->create();
        const double rm = m_rmEff[pts[i].det] > 0.0 ? m_rmEff[pts[i].det] : 1.0;
        // Two unpaired views of a layer can borrow the same coordinate and
        // land on exactly the same point, which k4CLUE 01-00-09 does not
        // survive (heap corruption on GENIE ref_a, 2026-10-23): a shift of
        // 1e-6 R_M per index keeps every point distinct.
        h.setPosition({static_cast<float>(pts[i].x / rm + 1e-6 * double(i)),
                       static_cast<float>(pts[i].y / rm),
                       static_cast<float>(pts[i].layer * m_k4ClueLayerScale.value())});
        h.setEnergy(static_cast<float>(pts[i].energy));
        // layer = 0 on purpose: k4CLUE sizes per-layer arrays for CLD's ECAL
        // (maxLayer), and the SND's 184 layers run past them -- the 3D
        // clustering needs only the position, the depth is in z.
        h.setCellID(static_cast<uint64_t>(i) << 18);
      }
      // Optional padding (K4CluePadTo > 0), for k4CLUE 01-00-09, which
      // corrupted its heap when an event held more points than any before
      // it: every event padded to K4CluePadTo points with zero-energy
      // dummies upstream of the detector -- outliers, beyond the real
      // points' indices, ignored when the clusters are read back.
      if (m_k4CluePadTo.value() > 0 &&
          pts.size() > static_cast<std::size_t>(m_k4CluePadTo.value()))
        warning() << "[SNDHadronicClusterer] " << pts.size()
                  << " points exceed K4CluePadTo = " << m_k4CluePadTo.value()
                  << ": k4CLUE may crash" << endmsg;
      for (int i = static_cast<int>(pts.size()); i < m_k4CluePadTo.value(); ++i) {
        auto h = hits->create();
        h.setPosition({static_cast<float>(-20.0 + 40.0 * ((i * 37) % 997) / 997.0),
                       static_cast<float>(-20.0 + 40.0 * ((i * 61) % 991) / 991.0),
                       static_cast<float>(-10.0 - 1e-3 * i)});
        h.setEnergy(0.0f);
        h.setCellID(static_cast<uint64_t>(i) << 18);
      }
      m_outPoints->put(std::move(hits));
      m_outEmpty->put(std::make_unique<edm4hep::CalorimeterHitCollection>());
      label.assign(pts.size(), -1);
    } else if (m_alg == Alg::K4Clue) {
      label.assign(pts.size(), -1);
      const auto* cc = m_inK4Clue->get();
      if (cc)
        for (const auto& cl : *cc) {
          const int k = nClusters++;
          for (const auto& h : cl.getHits()) {
            const auto i = static_cast<std::size_t>(h.getCellID() >> 18);
            if (i < pts.size()) label[i] = k;
          }
        }
      seedRho.assign(nClusters, 0.0);
    } else if (m_alg == Alg::Truth) {
      // hit -> dominating particle, then each point to the particle with
      // most of its hits' energy
      std::map<Key, int> owner;
      if (const auto* tc = m_inTruth->get())
        for (const auto& c : *tc) {
          const auto sp = c.getShapeParameters();
          if (sp.empty()) continue;
          for (const auto& h : c.getHits()) owner[keyOf(h)] = static_cast<int>(sp[0]);
        }
      std::map<int, int> clusterOf;
      label.assign(pts.size(), -1);
      for (std::size_t i = 0; i < pts.size(); ++i) {
        std::map<int, double> e;
        for (const auto& m : members[i])
          for (const auto& h : m.getHits()) {
            auto it = owner.find(keyOf(h));
            if (it != owner.end()) e[it->second] += h.getEnergy();
          }
        if (e.empty()) continue;
        const int p = std::max_element(e.begin(), e.end(), [](const auto& a, const auto& b) {
          return a.second < b.second; })->first;
        auto [it, fresh] = clusterOf.try_emplace(p, nClusters);
        if (fresh) ++nClusters;
        label[i] = it->second;
      }
      seedRho.assign(nClusters, 0.0);
    } else if (m_alg == Alg::ArborHits) {
      // the layer clusters of the points, indexed, and their hits
      std::map<Key, int> lcIndex;
      std::vector<snd::arborhits::Hit> ahits;
      for (const auto& mem : members)
        for (const auto& m : mem) {
          const Key k = keyOf(m);
          if (lcIndex.count(k)) continue;
          const int ci = static_cast<int>(lcIndex.size());
          lcIndex[k] = ci;
          const auto msp = m.getShapeParameters();
          if (msp.empty()) continue;
          const int det = m.getType() / 10, view = m.getType() % 10;
          auto lit = m_layerIndex.find({det, static_cast<int>(msp[0])});
          if (lit == m_layerIndex.end()) continue;
          const double d = lit->second < static_cast<int>(m_depthX0.size())
                               ? m_depthX0[lit->second] : 0.0;
          for (const auto& h : m.getHits()) {
            const auto& hp = h.getPosition();
            ahits.push_back({det, view, lit->second, d, hp.x, hp.y, hp.z,
                             h.getEnergy(), ci});
          }
        }
      snd::arborhits::Params ap;
      ap.arbor = m_arborPar;
      ap.rm = {m_rmEff[0], m_rmEff[1], m_rmEff[2]};
      ap.tanStereo = m_tanStereo;
      const auto res = snd::arborhits::run(ahits, static_cast<int>(lcIndex.size()), ap);
      nClusters = res.nClusters;
      arborRoots = res.roots;
      label.assign(pts.size(), -1);
      for (std::size_t i = 0; i < pts.size(); ++i) {
        std::map<int, double> e;
        for (const auto& m : members[i]) {
          const int l = res.lcLabel[lcIndex[keyOf(m)]];
          if (l >= 0) e[l] += m.getEnergy();
        }
        if (!e.empty())
          label[i] = std::max_element(e.begin(), e.end(), [](const auto& a, const auto& b) {
            return a.second < b.second; })->first;
      }
      seedRho.assign(nClusters, 0.0);
    } else if (m_alg == Alg::Choose) {
      // Classify, then choose. B (the hadronic specialist, which merges
      // widely) proposes the showers; A (the electromagnetic one, which keeps
      // showers apart) subdivides them. Each shower of B is classified from
      // its shape: an electromagnetic one takes A's partition of its points; a
      // hadronic one stays whole, except the sub-clusters of A inside it that
      // are themselves electromagnetic and start within ChooseEMStartX0 of the
      // shower's start -- a primary EM shower (the electron of a nu_e CC
      // event) that B swallowed together with the hadrons at the vertex.
      std::vector<int> everyPoint(pts.size());
      std::iota(everyPoint.begin(), everyPoint.end(), 0);
      std::vector<int> labA, labB;
      std::vector<double> rhoA, rhoB;
      const int nA = pointAlg(m_chA, everyPoint, labA, rhoA);
      const int nB = pointAlg(m_chB, everyPoint, labB, rhoB, &m_chNuParB);
      auto depth = [&](int i) {
        return pts[i].layer < static_cast<int>(m_depthX0.size()) ? m_depthX0[pts[i].layer] : 0.0;
      };
      std::vector<std::vector<int>> inB(nB);
      for (int i = 0; i < static_cast<int>(pts.size()); ++i)
        if (labB[i] >= 0) inB[labB[i]].push_back(i);
      label.assign(pts.size(), -1);
      std::map<int, int> outA;                     // A label -> output, shared across showers
      auto aCluster = [&](int a) {
        auto [it, fresh] = outA.try_emplace(a, nClusters);
        if (fresh) { ++nClusters; seedRho.push_back(a < static_cast<int>(rhoA.size()) ? rhoA[a] : 0.0); }
        return it->second;
      };
      for (int b = 0; b < nB; ++b) {
        const auto& idx = inB[b];
        if (idx.empty()) continue;
        ++m_chRegions;
        const bool em = emProbability(shapeOf(idx)) > m_chThreshold.value();
        if (em) {
          ++m_chEmRegions;
          if (m_chEmFromB.value()) {               // the EM shower as B merged it
            const int whole = nClusters++;
            seedRho.push_back(rhoB[b]);
            for (int i : idx) label[i] = whole;
          } else {
            for (int i : idx) label[i] = labA[i] >= 0 ? aCluster(labA[i]) : -1;
          }
          continue;
        }
        double start = std::numeric_limits<double>::infinity();
        int startLayer = 0;
        std::map<int, std::vector<int>> sub;       // A sub-clusters inside this shower
        for (int i : idx) {
          if (depth(i) < start) { start = depth(i); startLayer = pts[i].layer; }
          if (labA[i] >= 0) sub[labA[i]].push_back(i);
        }
        double step = 0.0;
        if (startLayer > 0 && startLayer < static_cast<int>(m_depthX0.size()))
          step = m_depthX0[startLayer] - m_depthX0[startLayer - 1];
        for (int l = startLayer + 1; l < static_cast<int>(m_depthX0.size()) && l <= startLayer + 1; ++l)
          step = std::max(step, m_depthX0[l] - m_depthX0[l - 1]);
        const double emWindow = std::max(m_chEmStart.value(), m_chEmStartLayers.value() * step);
        std::set<int> keepApart;
        for (const auto& [a, sp] : sub) {
          if (static_cast<int>(sp.size()) < m_chMinPoints.value()) continue;
          double sa = std::numeric_limits<double>::infinity();
          for (int i : sp) sa = std::min(sa, depth(i));
          // window: ChooseEMStartX0, or ChooseEMStartLayers layer steps where
          // the shower starts if that is longer (a coarse stack)
          if (sa - start > emWindow) continue;
          if (emProbability(shapeOf(sp)) > m_chThreshold.value()) keepApart.insert(a);
        }
        m_chSeparated += keepApart.size();
        const int whole = nClusters++;
        seedRho.push_back(rhoB[b]);
        for (int i : idx)
          label[i] = (labA[i] >= 0 && keepApart.count(labA[i])) ? aCluster(labA[i]) : whole;
      }
      // points B left out but A clustered
      for (int i = 0; i < static_cast<int>(pts.size()); ++i)
        if (labB[i] < 0 && labA[i] >= 0) label[i] = aCluster(labA[i]);
      (void)nA;
    } else if (m_alg == Alg::Hybrid) {
      // Two algorithms, each where it is best: A's clusters that look
      // electromagnetic are kept whole, and the points they leave are
      // clustered again by B.
      std::vector<int> everyPoint(pts.size());
      std::iota(everyPoint.begin(), everyPoint.end(), 0);
      std::vector<int> labA;
      std::vector<double> rhoA;
      const int nA = pointAlg(m_hybA, everyPoint, labA, rhoA);
      std::vector<std::vector<int>> inA(nA);
      for (int i = 0; i < static_cast<int>(pts.size()); ++i)
        if (labA[i] >= 0) inA[labA[i]].push_back(i);
      label.assign(pts.size(), -1);
      for (int c = 0; c < nA; ++c) {
        if (!emLike(inA[c])) continue;
        for (int i : inA[c]) label[i] = nClusters;
        seedRho.push_back(rhoA[c]);
        ++nClusters;
      }
      m_hybEmCount += nClusters;
      std::vector<int> rest;
      for (int i = 0; i < static_cast<int>(pts.size()); ++i)
        if (label[i] < 0) rest.push_back(i);
      std::vector<int> labB;
      std::vector<double> rhoB;
      const int nB = pointAlg(m_hybB, rest, labB, rhoB);
      for (int i : rest)
        if (labB[i] >= 0) label[i] = nClusters + labB[i];
      nClusters += nB;
      seedRho.insert(seedRho.end(), rhoB.begin(), rhoB.end());
    } else if (m_trail.value() == "off") {
      std::vector<int> everyPoint(pts.size());
      std::iota(everyPoint.begin(), everyPoint.end(), 0);
      nClusters = pointAlg(m_alg, everyPoint, label, seedRho);
    } else {
      // Trail extraction. A charged particle's minimum-ionising trail leaving a
      // dense shower is otherwise zipped into it: along the trail the density
      // rises towards the shower, so every trail point follows the next one
      // upstream. Trail points -- MIP-like (at most TrailMaxMIP per view) and
      // alone in their plane within one R_M,eff -- are kept out of the density
      // step and given back afterwards: TrailExtraction = truth (an oracle) to
      // the cluster dominated by the same MC particle, or a cluster of their own.
      std::vector<int> rest;
      std::vector<int> trail;
      const bool byTracks = m_trail.value() == "tracks";
      auto flagged = [&](int i) {     // every member is a track trail (SNDLayerClusterer)
        for (const auto& m : members[i]) {
          const auto sp = m.getShapeParameters();
          if (sp.size() < 6 || sp[5] < 0.5f) return false;
        }
        return !members[i].empty();
      };
      for (int i = 0; i < static_cast<int>(pts.size()); ++i) {
        if (byTracks) { (flagged(i) ? trail : rest).push_back(i); continue; }
        const double nv = std::max<std::size_t>(1, members[i].size());
        bool isTrail = ptMips[i] / nv <= m_trailMaxMip.value();
        if (isTrail) {
          const double rm = m_rmEff[pts[i].det] > 0.0 ? m_rmEff[pts[i].det] : 1.0;
          for (int j = 0; j < static_cast<int>(pts.size()) && isTrail; ++j)
            if (j != i && pts[j].layer == pts[i].layer &&
                std::hypot(pts[j].x - pts[i].x, pts[j].y - pts[i].y) < rm)
              isTrail = false;
        }
        (isTrail ? trail : rest).push_back(i);
      }
      nClusters = pointAlg(m_alg, rest, label, seedRho);
      m_trailCount += trail.size();
      auto particleOf = [&](int i) {
        std::map<int, double> e;
        for (const auto& m : members[i])
          for (const auto& h : m.getHits()) {
            auto it = hitOwner.find(keyOf(h));
            if (it != hitOwner.end()) e[it->second] += h.getEnergy();
          }
        if (e.empty()) return -1;
        return std::max_element(e.begin(), e.end(), [](const auto& a, const auto& b) {
          return a.second < b.second; })->first;
      };
      if (byTracks) {
        // one cluster per track: the trail points that share its cells
        std::map<uint64_t, int> cellTrack;
        int nt = 0;
        for (const auto& h : m_trackHandles)
          if (const auto* tc = h->get())
            for (const auto& t : *tc) {
              for (const auto& th : t.getTrackerHits()) cellTrack.emplace(th.getCellID(), nt);
              ++nt;
            }
        std::map<int, int> trackLabel;
        for (int i : trail) {
          int tk = -1;
          for (const auto& m : members[i]) {
            for (const auto& h : m.getHits()) {
              auto it = cellTrack.find(h.getCellID());
              if (it != cellTrack.end()) { tk = it->second; break; }
            }
            if (tk >= 0) break;
          }
          auto [jt, fresh] = trackLabel.try_emplace(tk, nClusters);
          if (fresh) { ++nClusters; seedRho.push_back(0.0); }
          label[i] = jt->second;
        }
      } else {
      // the cluster holding most of each particle's (non-trail) energy
      std::map<int, std::map<int, double>> byParticle;
      for (int i : rest)
        if (label[i] >= 0) {
          const int p = particleOf(i);
          if (p >= 0) byParticle[p][label[i]] += pts[i].energy;
        }
      std::map<int, int> own;
      for (int i : trail) {
        const int p = particleOf(i);
        auto it = byParticle.find(p);
        if (p >= 0 && it != byParticle.end()) {
          label[i] = std::max_element(it->second.begin(), it->second.end(), [](const auto& a, const auto& b) {
            return a.second < b.second; })->first;
        } else {
          auto [jt, fresh] = own.try_emplace(p, nClusters);
          if (fresh) { ++nClusters; seedRho.push_back(0.0); }
          label[i] = jt->second;
        }
      }
      }
    }

    // --- 2b. track anchoring --------------------------------------------------
    // A charged hadron crosses tens of X0 as a minimum-ionising trail before it
    // showers, and ACTS reconstructs that trail. Each track claims the points
    // that share its cells. A cluster holding two or more tracks is split:
    // every point goes to the track whose trajectory, continued straight from
    // where the trail ends, passes nearest (in R_M,eff). A cluster holding none
    // that lies downstream inside the cone of exactly one track joins that
    // track's cluster -- the direction is the track's, measured, not a shower
    // axis guessed from the fragments.
    if (m_trackAnchor.value() && nClusters > 0) {
      struct Anchor { double xe = 0, ye = 0, ze = 0, zs = 0, tx = 0, ty = 0; std::set<uint64_t> cells; };
      std::vector<Anchor> anchors;
      for (const auto& h : m_trackHandles) {
        const auto* tc = h->get();
        if (!tc) continue;
        for (const auto& t : *tc) {
          std::vector<std::array<double, 3>> hp;
          Anchor a;
          for (const auto& th : t.getTrackerHits()) {
            const auto p = th.getPosition();
            hp.push_back({p.x, p.y, p.z});
            a.cells.insert(th.getCellID());
          }
          if (static_cast<int>(hp.size()) < m_trackAnchorMinHits.value()) continue;
          std::sort(hp.begin(), hp.end(), [](const auto& u, const auto& v) { return u[2] < v[2]; });
          // a straight line through all the hits (no field in the silicon)
          const std::size_t n0 = 0;
          double sw = 0, sz = 0, sx = 0, sy = 0, szz = 0, szx = 0, szy = 0;
          for (std::size_t k = n0; k < hp.size(); ++k) {
            sw += 1; sz += hp[k][2]; sx += hp[k][0]; sy += hp[k][1];
            szz += hp[k][2] * hp[k][2]; szx += hp[k][2] * hp[k][0]; szy += hp[k][2] * hp[k][1];
          }
          const double vz = szz / sw - (sz / sw) * (sz / sw);
          if (vz > 1.0) {
            a.tx = (szx / sw - (sz / sw) * (sx / sw)) / vz;
            a.ty = (szy / sw - (sz / sw) * (sy / sw)) / vz;
          }
          // the line's point at the last hit, and the first hit's depth
          a.ze = hp.back()[2]; a.zs = hp.front()[2];
          a.xe = sx / sw + a.tx * (a.ze - sz / sw); a.ye = sy / sw + a.ty * (a.ze - sz / sw);
          anchors.push_back(std::move(a));
        }
      }
      // One particle, several tracks: an EM shower or a hadron's trail can give
      // two candidates. Lines within TrackAnchorDuplicateMoliere R_M,eff of each
      // other at both ends of their common depth range are one anchor.
      {
        const double rm0 = m_rmEff[0] > 0.0 ? m_rmEff[0] : 1.0;
        std::vector<bool> drop(anchors.size(), false);
        auto at = [&](const Anchor& a, double z) {
          return std::array<double, 2>{a.xe + a.tx * (z - a.ze), a.ye + a.ty * (z - a.ze)};
        };
        for (std::size_t a = 0; a < anchors.size(); ++a)
          for (std::size_t b = a + 1; b < anchors.size(); ++b) {
            if (drop[a] || drop[b]) continue;
            const double z0 = std::max(anchors[a].zs, anchors[b].zs), z1 = std::min(anchors[a].ze, anchors[b].ze);
            const double za = z1 > z0 ? z0 : std::min(anchors[a].ze, anchors[b].ze);
            const double zb = z1 > z0 ? z1 : za;
            bool same = true;
            for (double z : {za, zb}) {
              const auto pa = at(anchors[a], z), pb = at(anchors[b], z);
              if (std::hypot(pa[0] - pb[0], pa[1] - pb[1]) > m_trackAnchorDup.value() * rm0) same = false;
            }
            if (!same) continue;
            // keep the longer one, with both sets of cells
            const std::size_t keep = anchors[a].cells.size() >= anchors[b].cells.size() ? a : b;
            const std::size_t gone = keep == a ? b : a;
            anchors[keep].cells.insert(anchors[gone].cells.begin(), anchors[gone].cells.end());
            drop[gone] = true; ++m_taDup;
          }
        std::vector<Anchor> kept;
        for (std::size_t a = 0; a < anchors.size(); ++a)
          if (!drop[a]) kept.push_back(std::move(anchors[a]));
        anchors.swap(kept);
      }
      if (!anchors.empty()) {
        const int na = static_cast<int>(anchors.size());
        std::vector<int> ptAnchor(pts.size(), -1);
        for (std::size_t i = 0; i < pts.size(); ++i)
          for (const auto& m : members[i]) {
            for (const auto& h : m.getHits())
              for (int k = 0; k < na && ptAnchor[i] < 0; ++k)
                if (anchors[k].cells.count(h.getCellID())) ptAnchor[i] = k;
            if (ptAnchor[i] >= 0) break;
          }
        auto rmOf = [&](int i) { return m_rmEff[pts[i].det] > 0.0 ? m_rmEff[pts[i].det] : 1.0; };
        auto lineDist = [&](int k, double x, double y, double z) {
          const auto& a = anchors[k];
          return std::hypot(x - (a.xe + a.tx * (z - a.ze)), y - (a.ye + a.ty * (z - a.ze)));
        };
        // split
        std::vector<std::set<int>> clA(nClusters);
        for (std::size_t i = 0; i < pts.size(); ++i)
          if (label[i] >= 0 && ptAnchor[i] >= 0) clA[label[i]].insert(ptAnchor[i]);
        const int before = nClusters;
        if (m_trackAnchorSplit.value())
          for (int c = 0; c < before; ++c) {
            if (clA[c].size() < 2) continue;
            std::map<int, int> lab;
            bool first = true;
            for (int k : clA[c]) { lab[k] = first ? c : nClusters++; first = false; }
            ++m_taSplit;
            for (std::size_t i = 0; i < pts.size(); ++i) {
              if (label[i] != c) continue;
              int k = ptAnchor[i];
              if (k < 0 || !lab.count(k)) {
                double best = std::numeric_limits<double>::infinity();
                for (const auto& [kk, l] : lab) {
                  const double d = lineDist(kk, pts[i].x, pts[i].y, ptZ[i]) / rmOf(static_cast<int>(i));
                  if (d < best) { best = d; k = kk; }
                }
              }
              label[i] = lab[k];
            }
          }
        // the cluster each anchor ended in
        std::vector<int> anchorLabel(na, -1);
        {
          std::vector<std::map<int, int>> votes(na);
          for (std::size_t i = 0; i < pts.size(); ++i)
            if (ptAnchor[i] >= 0 && label[i] >= 0) ++votes[ptAnchor[i]][label[i]];
          for (int k = 0; k < na; ++k)
            if (!votes[k].empty())
              anchorLabel[k] = std::max_element(votes[k].begin(), votes[k].end(), [](const auto& a, const auto& b) {
                return a.second < b.second; })->first;
        }
        // merge track-less clusters into the one track whose cone holds them
        if (m_trackAnchorMerge.value()) {
          std::vector<double> e(nClusters, 0), sx(nClusters, 0), sy(nClusters, 0), sz(nClusters, 0);
          std::vector<std::array<double, 3>> edet(nClusters, {0, 0, 0});
          std::vector<bool> hasA(nClusters, false);
          for (std::size_t i = 0; i < pts.size(); ++i) {
            const int c = label[i];
            if (c < 0) continue;
            const double w = pts[i].energy;
            e[c] += w; sx[c] += w * pts[i].x; sy[c] += w * pts[i].y; sz[c] += w * ptZ[i];
            edet[c][pts[i].det] += w;
            if (ptAnchor[i] >= 0) hasA[c] = true;
          }
          std::vector<int> into(nClusters, -1);
          for (int c = 0; c < nClusters; ++c) {
            if (hasA[c] || e[c] <= 0) continue;
            const double x = sx[c] / e[c], y = sy[c] / e[c], z = sz[c] / e[c];
            const int d = static_cast<int>(std::max_element(edet[c].begin(), edet[c].end()) - edet[c].begin());
            const double rm = m_rmEff[d] > 0.0 ? m_rmEff[d] : 1.0;
            int hit = -1, nhit = 0;
            for (int k = 0; k < na; ++k) {
              // the cone opens from the trail's end, or (TrackAnchorFromStart) from
              // where the trail starts: tracks run on into the shower, so their last
              // hit is not where the hadron interacted
              const double z0 = m_trackAnchorFromStart.value() ? anchors[k].zs : anchors[k].ze;
              if (anchorLabel[k] < 0 || z <= z0) continue;
              const double reach = m_trackAnchorRadius.value() * rm +
                                   std::tan(m_trackAnchorCone.value()) * (z - z0);
              if (lineDist(k, x, y, z) < reach) { ++nhit; hit = k; }
            }
            if (nhit == 1) into[c] = anchorLabel[hit];
          }
          for (std::size_t i = 0; i < pts.size(); ++i)
            if (label[i] >= 0 && into[label[i]] >= 0) { label[i] = into[label[i]]; }
          for (int c = 0; c < nClusters; ++c) m_taMerged += into[c] >= 0;
        }
        m_taTracks += na;
        seedRho.resize(nClusters, 0.0);
      }
    }

    std::vector<std::vector<int>> byCluster(nClusters);
    for (int i = 0; i < static_cast<int>(pts.size()); ++i)
      if (label[i] >= 0) byCluster[label[i]].push_back(i);

    for (int k = 0; k < nClusters; ++k) {
      const auto& idx = byCluster[k];
      if (idx.empty()) continue;
      double e = 0.0, sx = 0.0, sy = 0.0, sz = 0.0, eMtc = 0.0;
      int lo = 1 << 30, hi = -1;
      std::set<int> layers;
      for (int i : idx) {
        const double w = pts[i].energy;
        e += w; sx += w * pts[i].x; sy += w * pts[i].y; sz += w * ptZ[i];
        if (pts[i].det == 2) eMtc += w;
        lo = std::min(lo, pts[i].layer);
        hi = std::max(hi, pts[i].layer);
        layers.insert(pts[i].layer);
      }
      if (e <= 0.0) continue;
      const double cx = sx / e, cy = sy / e, cz = sz / e;

      // Axis: first a straight energy-weighted fit x(z), y(z) through the
      // points, which seeds the fit on the hits.
      double dx = 0.0, dy = 0.0, dz = 1.0;
      if (layers.size() >= 2) {
        double szz = 0.0, szx = 0.0, szy = 0.0;
        for (int i : idx) {
          const double w = pts[i].energy, u = ptZ[i] - cz;
          szz += w * u * u;
          szx += w * u * (pts[i].x - cx);
          szy += w * u * (pts[i].y - cy);
        }
        if (szz > 0.0) { dx = szx / szz; dy = szy / szz; }
        const double nrm = std::sqrt(dx * dx + dy * dy + 1.0);
        dx /= nrm; dy /= nrm; dz = 1.0 / nrm;
      }

      // Shower shape, and the axis refitted on the hits view by view.
      std::vector<snd::shape::Hit> sh;
      for (int i : idx)
        for (const auto& m : members[i]) {
          const auto msp = m.getShapeParameters();
          if (msp.empty()) continue;
          const int det = m.getType() / 10, view = m.getType() % 10;
          auto lit = m_layerIndex.find({det, static_cast<int>(msp[0])});
          if (lit == m_layerIndex.end()) continue;
          for (const auto& h : m.getHits()) {
            const auto [px, py] = m_cells->of(det, view, h.getCellID());
            const auto& hp = h.getPosition();
            sh.push_back({det, view, lit->second, hp.x, hp.y, hp.z,
                          h.getEnergy(), h.getEnergyError(), px, py});
          }
        }
      snd::shape::Axis seed;
      seed.z0 = cz; seed.x0 = cx; seed.y0 = cy;
      seed.tx = dz > 0.0 ? dx / dz : 0.0;
      seed.ty = dz > 0.0 ? dy / dz : 0.0;
      const std::array<double, 3> rmEff{m_rmEff[0], m_rmEff[1], m_rmEff[2]};
      const auto axis = snd::shape::fitAxis(sh, seed, rmEff, m_tanStereo);
      if (axis.ok) {
        const auto d = snd::shape::withBeamPrior(axis, m_axisBeamPrior.value());
        const double nrm = std::sqrt(d.tx * d.tx + d.ty * d.ty + 1.0);
        dx = d.tx / nrm; dy = d.ty / nrm; dz = 1.0 / nrm;
      }
      // The direction from the onset alone, when asked; the shape variables
      // keep the axis of the whole cluster.
      if (m_axisOnsetX0.value() > 0.0) {
        const auto onset = snd::shape::onsetHits(sh, m_depthX0, m_axisOnsetX0.value(),
                                                 m_axisOnsetMinLayers.value());
        const auto ax = snd::shape::fitAxis(onset, axis.ok ? axis : seed, rmEff,
                                            m_tanStereo);
        if (ax.ok) {
          const double nrm = std::sqrt(ax.tx * ax.tx + ax.ty * ax.ty + 1.0);
          dx = ax.tx / nrm; dy = ax.ty / nrm; dz = 1.0 / nrm;
          ++m_onsetAxisCount;
        }
      }
      const auto shapeVars = snd::shape::compute(
          sh, axis.ok ? axis : seed, m_depthX0, m_depthLambda, rmEff,
          m_tanStereo);

      auto c = out->create();
      c.setType(100 + k);
      c.setEnergy(static_cast<float>(e));
      c.setPosition({static_cast<float>(cx), static_cast<float>(cy),
                     static_cast<float>(cz)});
      c.addToShapeParameters(static_cast<float>(idx.size()));
      c.addToShapeParameters(static_cast<float>(layers.size()));
      c.addToShapeParameters(static_cast<float>(lo));
      c.addToShapeParameters(static_cast<float>(hi));
      c.addToShapeParameters(static_cast<float>(dx));
      c.addToShapeParameters(static_cast<float>(dy));
      c.addToShapeParameters(static_cast<float>(dz));
      c.addToShapeParameters(static_cast<float>(seedRho[k]));
      c.addToShapeParameters(static_cast<float>(eMtc));
      for (double sv : shapeVars) c.addToShapeParameters(static_cast<float>(sv));
      {
        const snd::arborhits::Root rt =
            k < static_cast<int>(arborRoots.size()) ? arborRoots[k] : snd::arborhits::Root{};
        for (double v : {rt.z, rt.x, rt.y, rt.tx, rt.ty})
          c.addToShapeParameters(static_cast<float>(v));
      }
      for (int i : idx)
        for (const auto& m : members[i]) c.addToClusters(m);
      ++m_nClusters;
    }

    long nOut = 0;
    for (int c : label) if (c < 0) ++nOut;
    m_nPoints += pts.size();
    m_nOutliers += nOut;
    ++m_nEvents;
    m_out->put(std::move(out));
    return StatusCode::SUCCESS;
  }

  StatusCode finalize() override {
    if (m_nEvents > 0)
      info() << "[SNDHadronicClusterer] " << m_nEvents << " events: "
             << double(m_nPoints) / m_nEvents << " layer points and "
             << double(m_nClusters) / m_nEvents
             << " 3D clusters per event; "
             << (m_nPoints ? 100.0 * m_nOutliers / m_nPoints : 0.0)
             << " % of the points left unclustered" << endmsg;
    if (m_cells)
      for (const auto& [dv, p] : m_cells->known())
        info() << "[SNDHadronicClusterer] cell size det " << dv.first
               << " view " << dv.second << ": (" << p.first << ", "
               << p.second << ") mm" << endmsg;
    if (m_alg == Alg::NuClue && m_nEvents > 0)
      info() << "[SNDHadronicClusterer] NuCLUE: " << double(m_nuMergedCount) / m_nEvents
             << " vertex-pointing merges and " << double(m_nuHaloCount) / m_nEvents
             << " halo points, " << double(m_nuAxisCount) / m_nEvents
             << " axis merges (" << double(m_nuAxisVetoCount) / m_nEvents
             << " vetoed: from the vertex) and " << double(m_nuWeakCount) / m_nEvents
             << " weak points per event" << endmsg;
    if (m_trail.value() != "off" && m_nEvents > 0)
      info() << "[SNDHadronicClusterer] trail extraction (" << m_trail.value() << "): "
             << double(m_trailCount) / m_nEvents << " trail points per event" << endmsg;
    if (m_trackAnchor.value() && m_nEvents > 0)
      info() << "[SNDHadronicClusterer] track anchoring: " << double(m_taTracks) / m_nEvents
             << " tracks (" << double(m_taDup) / m_nEvents << " duplicates folded), "
             << double(m_taSplit) / m_nEvents << " clusters split, "
             << double(m_taMerged) / m_nEvents << " merged per event" << endmsg;
    if (m_alg == Alg::Choose && m_nEvents > 0)
      info() << "[SNDHadronicClusterer] Choose: " << double(m_chRegions) / m_nEvents
             << " shower regions per event, " << double(m_chEmRegions) / std::max(1L, m_chRegions)
             << " of them electromagnetic; " << double(m_chSeparated) / m_nEvents
             << " EM sub-clusters kept apart from hadronic showers per event" << endmsg;
    if (m_alg == Alg::Hybrid && m_nEvents > 0)
      info() << "[SNDHadronicClusterer] Hybrid: " << double(m_hybEmCount) / m_nEvents
             << " EM-like clusters kept per event" << endmsg;
    if (m_axisOnsetX0.value() > 0.0 && m_nEvents > 0)
      info() << "[SNDHadronicClusterer] onset axis (" << m_axisOnsetX0.value()
             << " X0, >= " << m_axisOnsetMinLayers.value() << " layers) used for "
             << double(m_onsetAxisCount) / m_nEvents << " clusters per event"
             << endmsg;
    if (m_cone && m_nNoVertex > 0)
      info() << "[SNDHadronicClusterer] no vertex in " << m_nNoVertex
             << " events: cones opened from the event barycentre" << endmsg;
    return Gaudi::Algorithm::finalize();
  }

private:
  // (x, y) of a view pair, or of a single view's measured coordinate.
  template <typename C>
  void xyOf(int det, const C* a, const C* b, double* x, double* y) const {
    if (det == 0) {           // SiTarget: a = X view, b = Y view
      *x = a->cluster.getPosition().x;
      *y = b ? b->cluster.getPosition().y : 0.0;
      return;
    }
    // MTC SciFi: a = U (+alpha), b = V (-alpha); s_raw = x -+ y tan(alpha)
    const double sU = a->cluster.getPosition().x;
    if (!b) { *x = sU; *y = 0.0; return; }
    const double sV = b->cluster.getPosition().x;
    *x = 0.5 * (sU + sV);
    *y = (m_tanStereo != 0.0) ? (sV - sU) / (2.0 * m_tanStereo) : 0.0;
  }

  Gaudi::Property<std::vector<std::string>> m_clusterCollections{
      this, "ClusterCollections", {}, "Layer cluster collections"};
  Gaudi::Property<std::string> m_muonPID{
      this, "MuonPID", "MuonPID", "SNDMuonFinder's ParticleIDs"};
  Gaudi::Property<std::string> m_outputCollection{
      this, "OutputCollection", "HadronicClusters", "3D clusters to write"};
  Gaudi::Property<std::string> m_compactFile{
      this, "CompactFile", "",
      "Compact for the layer sequence; only read if no geometry is loaded"};
  Gaudi::Property<double> m_mtcStereoDeg{
      this, "MTCStereoAngleDeg", 5.0, "SciFi stereo angle [deg]"};
  Gaudi::Property<bool> m_excludeCorridor{
      this, "ExcludeMuonCorridor", true,
      "Leave the event muon's corridor clusters out of CLUE3D (False when "
      "SNDPFOBuilder subtracts the muon along its trajectory)"};
  Gaudi::Property<bool> m_trackAnchor{
      this, "TrackAnchoring", false,
      "After the 3D clustering: split clusters holding two or more tracks along "
      "the tracks' trajectories, and merge track-less downstream clusters into "
      "the one track whose cone holds them"};
  Gaudi::Property<std::vector<std::string>> m_trackAnchorColls{
      this, "TrackAnchorCollections", {"GlobalTracks"}, "Track anchoring: the track collections"};
  Gaudi::Property<int> m_trackAnchorMinHits{
      this, "TrackAnchorMinHits", 5, "Track anchoring: a track needs at least this many hits"};
  Gaudi::Property<double> m_trackAnchorRadius{
      this, "TrackAnchorRadiusMoliere", 3.0,
      "Track anchoring merge: cone radius at the trail's end [R_M,eff]"};
  Gaudi::Property<double> m_trackAnchorCone{
      this, "TrackAnchorCone", 0.3, "Track anchoring merge: cone half-angle beyond the trail [rad]"};
  Gaudi::Property<double> m_trackAnchorDup{
      this, "TrackAnchorDuplicateMoliere", 1.0,
      "Track anchoring: two tracks within this many R_M,eff at both ends of their "
      "common depth range are one particle"};
  Gaudi::Property<bool> m_trackAnchorFromStart{
      this, "TrackAnchorFromStart", false,
      "Track anchoring merge: the cone opens from the trail's first hit, not its last"};
  Gaudi::Property<bool> m_trackAnchorSplit{this, "TrackAnchorSplit", true, "Track anchoring: split"};
  Gaudi::Property<bool> m_trackAnchorMerge{this, "TrackAnchorMerge", true, "Track anchoring: merge"};
  Gaudi::Property<std::string> m_trail{
      this, "TrailExtraction", "off",
      "Keep minimum-ionising trails out of the density step: off; truth (an "
      "oracle: trail points given back to the cluster of their MC particle); or "
      "tracks (trail points = layer clusters SNDLayerClusterer marked as track "
      "trails, one cluster per track, TrackAnchorCollections)"};
  Gaudi::Property<double> m_trailMaxMip{
      this, "TrailMaxMIP", 2.0, "Trail extraction: a trail point holds at most this many MIPs per view"};
  Gaudi::Property<std::string> m_pairing{
      this, "PointPairing", "energy",
      "How the two views of a plane are paired into points: energy (the most "
      "compatible energies, default) or truth (an oracle: the same dominant MC "
      "particle; to measure what the pairing costs)"};
  Gaudi::Property<double> m_maxPairAsym{
      this, "MaxPairAsymmetry", 0.5,
      "Two views of a layer pair up only if |E1-E2|/(E1+E2) is below this"};
  Gaudi::Property<std::string> m_algorithm{
      this, "Algorithm", "cluemod",
      "3D clustering: cluemod (default; alias clue3d), cybercluster (alias "
      "cone), cyberclustermod, nuclue, arbor, arborhits, k4clue, truth, or "
      "points (writes the input of k4CLUE)"};
  Gaudi::Property<int> m_coneAxisMode{
      this, "ConeAxisMode", -1,
      "Cone axis: 0 vertex -> barycentre (CyberPFA), 1 the shower's own line "
      "fit (beam axis before it spans two depths), 2 own fit (vertex "
      "direction before); -1 = 0 for cybercluster, 2 for cyberclustermod"};
  Gaudi::Property<bool> m_axisMerging{
      this, "AxisMerging", true,
      "CyberCluster: merge cone clusters whose axes agree (CyberPFA's "
      "AxisMergingAlg)"};
  Gaudi::Property<double> m_mergeAngle{
      this, "MergeAngle", 0.3, "AxisMerging: largest angle between axes [rad]"};
  Gaudi::Property<std::vector<double>> m_mergeMoliere{
      this, "MergeRadiusMoliere", {1.0, 1.0, 1.8},
      "AxisMerging: barycentre-to-axis distance per detector [R_M,eff]"};
  Gaudi::Property<double> m_arborDepthX0{
      this, "ArborDepthX0", 3.0,
      "Arbor: forward link window [X0]; the next layer is always in it"};
  Gaudi::Property<std::vector<double>> m_arborMoliere{
      this, "ArborRadiusMoliere", {1.0, 1.0, 1.0},
      "Arbor: transverse link radius per detector [R_M,eff]"};
  Gaudi::Property<int> m_arborMinPoints{
      this, "ArborMinPoints", 3, "Arbor: smaller trees join a neighbour"};
  Gaudi::Property<std::string> m_pointHits{
      this, "PointHits", "SNDClusterPointHits",
      "Algorithm=points: the layer points as CalorimeterHits, for k4CLUE"};
  Gaudi::Property<std::string> m_emptyHits{
      this, "EmptyHits", "SNDClusterNoHits",
      "Algorithm=points: an empty hit collection for k4CLUE's second input"};
  Gaudi::Property<std::string> m_k4ClueEncodingKey{
      this, "K4ClueEncodingKey", "ECalBarrelCollection",
      "Algorithm=points: also publish the cellID encoding under this collection "
      "name. k4CLUE (01-00-09 and 01-01-00) reads it under CLD's "
      "ECalBarrelCollection whatever its input is called; empty = off"};
  Gaudi::Property<int> m_k4CluePadTo{
      this, "K4CluePadTo", 0,
      "Algorithm=points: pad every event to this many points. k4CLUE 01-00-09 "
      "corrupted its heap when the point count grew between events (8192 "
      "worked around it); 01-01-00 (key4hep 2026-04-08) does not, so the "
      "default is no padding"};
  Gaudi::Property<std::string> m_truthClusters{
      this, "TruthClusters", "TruthClusters",
      "Algorithm=truth: SNDTruthClusterer's clusters (particle in "
      "shapeParameters[0], its reco hits attached)"};
  Gaudi::Property<std::string> m_k4ClueClusters{
      this, "K4ClueClusters", "CLUEClusters",
      "Algorithm=k4clue: k4CLUE's output clusters"};
  Gaudi::Property<double> m_k4ClueLayerScale{
      this, "K4ClueLayerScale", 0.5,
      "Longitudinal coordinate of a point for k4CLUE, per layer, in the units "
      "of its critical distance (transverse units: R_M,eff)"};
  Gaudi::Property<double> m_nuDc{
      this, "NuClueCriticalDistance", 2.0,
      "NuCLUE: critical distance (density radius, seed separation) in the "
      "shower metric: transverse in R_M,eff, depth in NuClueDepthScaleX0. "
      "The defaults are round 3's choice (paper section 11)"};
  Gaudi::Property<double> m_nuDm{
      this, "NuClueFollowerDistance", 2.0,
      "NuCLUE: furthest a point may be from the denser point it follows"};
  Gaudi::Property<double> m_nuDepthScale{
      this, "NuClueDepthScaleX0", 1.0,
      "NuCLUE: radiation lengths of depth worth one R_M,eff transverse"};
  Gaudi::Property<std::vector<double>> m_nuRhoc{
      this, "NuClueCriticalDensity", {0.02, 0.04, 0.2},
      "NuCLUE: seed density per detector (SiTarget, SiPad, MTC) [GeV]"};
  Gaudi::Property<double> m_nuMergeAngle{
      this, "NuClueMergeAngle", 0.05,
      "NuCLUE: vertex-pointing merge, largest angle at the vertex between "
      "two clusters' barycentres [rad]; 0 = off"};
  Gaudi::Property<double> m_nuMergeRay{
      this, "NuClueMergeRayMoliere", 4.0,
      "NuCLUE: vertex-pointing merge, largest distance of the smaller "
      "cluster's barycentre from the ray vertex -> larger one [R_M,eff]"};
  Gaudi::Property<std::string> m_chAName{
      this, "ChooseEMAlgorithm", "nuclue",
      "Algorithm=choose: the clustering kept in regions classified electromagnetic"};
  Gaudi::Property<std::string> m_chBName{
      this, "ChooseHadAlgorithm", "nuclue",
      "Algorithm=choose: the clustering kept in regions classified hadronic"};
  Gaudi::Property<double> m_chBAxisRadius{
      this, "ChooseHadNuClueAxisRadiusMoliere", 3.0,
      "Choose with a NuCLUE hadronic pass: its own axis-merge radius (-1 = as A; round-4 choice 3)"};
  Gaudi::Property<double> m_chBAxisCone{
      this, "ChooseHadNuClueAxisCone", 0.3,
      "Choose with a NuCLUE hadronic pass: its own axis-merge cone [rad] (-1 = as A; round-4 choice 0.3)"};
  Gaudi::Property<std::vector<std::string>> m_chVars{
      this, "ChooseVariables", {}, "Choose: the ShowerVariables the classifier reads"};
  Gaudi::Property<std::vector<double>> m_chMean{this, "ChooseMean", {}, "Choose: standardisation means"};
  Gaudi::Property<std::vector<double>> m_chScale{this, "ChooseScale", {}, "Choose: standardisation scales"};
  Gaudi::Property<std::vector<double>> m_chCoef{this, "ChooseCoef", {}, "Choose: logistic coefficients"};
  Gaudi::Property<double> m_chIntercept{this, "ChooseIntercept", 0.0, "Choose: logistic intercept"};
  Gaudi::Property<bool> m_chEmFromB{
      this, "ChooseEMWhole", false,
      "Choose: a shower of B classified electromagnetic is kept whole (B's merge) "
      "instead of taking A's partition of it"};
  Gaudi::Property<double> m_chEmStart{
      this, "ChooseEMStartX0", 5.0,
      "Choose: an EM sub-cluster of A inside a hadronic shower of B is kept apart "
      "when it starts within this many X0 of the shower's start"};
  Gaudi::Property<double> m_chEmStartLayers{
      this, "ChooseEMStartLayers", 0.0,
      "Choose: the EM window is at least this many layer steps where the shower "
      "starts (two MTC layers are more than 5 X0); 0 = ChooseEMStartX0 only"};
  Gaudi::Property<int> m_chMinPoints{
      this, "ChooseEMMinPoints", 3, "Choose: an EM sub-cluster kept apart has at least this many points"};
  Gaudi::Property<double> m_chThreshold{
      this, "ChooseThreshold", 0.5, "Choose: a region is electromagnetic when P(EM) exceeds this"};
  Gaudi::Property<std::string> m_hybAName{
      this, "HybridEMAlgorithm", "nuclue",
      "Algorithm=hybrid: the algorithm whose electromagnetic-looking clusters are kept"};
  Gaudi::Property<std::string> m_hybBName{
      this, "HybridHadAlgorithm", "cluemod",
      "Algorithm=hybrid: the algorithm that clusters the points left over"};
  Gaudi::Property<double> m_hybEmRms{
      this, "HybridEMRMS", 1.0,
      "Hybrid: an EM-like cluster's energy-weighted transverse RMS about its "
      "axis is below this many effective Moliere radii"};
  Gaudi::Property<double> m_hybMinMipPerLayer{
      this, "HybridEMMinMIPPerLayer", 3.0,
      "Hybrid: an EM-like cluster holds at least this many MIPs per layer (a "
      "minimum-ionising track does not)"};
  Gaudi::Property<int> m_hybMinLayers{
      this, "HybridEMMinLayers", 3, "Hybrid: an EM-like cluster spans at least this many layers"};
  Gaudi::Property<bool> m_nuWeak{
      this, "NuClueWeakFollow", false,
      "NuCLUE (off by default: round 3 found no gain once their energy is kept): points that do not measure their position (unpaired view, "
      "cell wider than R_M,eff) neither seed, lead nor add density; they "
      "follow, or join the nearest cluster within the halo reach"};
  Gaudi::Property<bool> m_nuTrailRule{
      this, "NuClueTrailRule", false,
      "NuCLUE: a MIP-like point (TrailMaxMIP per view) only follows, or joins "
      "through the halo, points at its own depth or downstream"};
  Gaudi::Property<double> m_nuGran{
      this, "NuClueGranularityScale", 1.0,
      "NuCLUE: a stack's transverse scale is max(R_M,eff, this x its coarsest "
      "cell); 0 = R_M,eff only"};
  Gaudi::Property<bool> m_nuWeakSeed{
      this, "NuClueWeakSeed", false,
      "NuCLUE with NuClueWeakFollow: a weak point may still seed when no "
      "real point lies within the critical distance"};
  Gaudi::Property<double> m_nuAxisRadius{
      this, "NuClueAxisRadiusMoliere", 0.0,
      "NuCLUE axis merge: a fragment starting downstream of a larger cluster "
      "joins it when its barycentre lies within this many R_M,eff of that "
      "cluster's axis (plus the cone); 0 = off"};
  Gaudi::Property<double> m_nuAxisCone{
      this, "NuClueAxisCone", 0.0,
      "NuCLUE axis merge: half-angle [rad] by which the merge radius grows "
      "downstream of the larger cluster's start"};
  Gaudi::Property<bool> m_nuAxisVeto{
      this, "NuClueAxisVertexVeto", false,
      "NuCLUE axis merge: never merge a fragment whose own axis points back to "
      "the event vertex (within NuClueAxisVetoRadiusMoliere) closer than to the "
      "larger cluster's start -- an independent particle, not a secondary"};
  Gaudi::Property<double> m_nuAxisVetoRadius{
      this, "NuClueAxisVetoRadiusMoliere", 2.0,
      "NuCLUE axis-merge veto: 'points at the vertex' within this many R_M,eff"};
  Gaudi::Property<double> m_nuAxisMinDepth{
      this, "NuClueAxisMinDepthX0", 3.0,
      "NuCLUE axis merge: the fragment must start at least this many X0 after "
      "the larger cluster (clusters starting together are never merged)"};
  Gaudi::Property<double> m_nuDepthStepScale{
      this, "NuClueDepthStepScale", 1.0,
      "NuCLUE: the depth unit is at least this many sampling steps (depth "
      "is not resolved below one step); 0 = NuClueDepthScaleX0 only. Default 1 "
      "since round 4: robust across layer thicknesses"};
  Gaudi::Property<double> m_nuDepthGap{
      this, "NuClueDepthGap", 1.0,
      "NuCLUE: sampling steps (X0 to the layer before) the depth distance "
      "does not count; 1 = consecutive layers are at zero depth distance"};
  Gaudi::Property<double> m_nuHalo{
      this, "NuClueHaloDistance", 8.0,
      "NuCLUE: outliers join the cluster of their nearest clustered point "
      "within this distance (shower metric); 0 = off"};
  Gaudi::Property<double> m_axisBeamPrior{
      this, "AxisBeamPrior", 0.0,
      "Cluster direction: each fitted slope combined with a Gaussian prior "
      "on the beam axis of this width per projection [rad], weighted by the "
      "slope's uncertainty from the fit; 0 = off"};
  Gaudi::Property<double> m_axisOnsetX0{
      this, "AxisOnsetX0", 0.0,
      "Cluster direction fitted on the hits of the first AxisOnsetX0 radiation "
      "lengths of the cluster only (its onset); 0 = on all its hits"};
  Gaudi::Property<int> m_axisOnsetMinLayers{
      this, "AxisOnsetMinLayers", 3,
      "The onset spans at least this many of the cluster's layers"};
  Gaudi::Property<double> m_coneAngle{
      this, "ConeAngle", 0.3, "Cone half-angle around a shower's axis [rad]"};
  Gaudi::Property<std::vector<double>> m_coneMinRadius{
      this, "ConeMinRadius", {10.0, 15.0, 40.0},
      "Smallest cone radius per detector (SiTarget, SiPad, MTC) [mm]"};
  Gaudi::Property<int> m_coneMaxLayerSkip{
      this, "ConeMaxLayerSkip", 2, "Empty layers a cone shower may jump"};
  Gaudi::Property<double> m_coneSeedMip{
      this, "ConeSeedMIP", 0.0,
      "MIPs an unlinked point needs to seed a cone shower (0: every point "
      "seeds, nothing is left out)"};
  Gaudi::Property<double> m_vertexSeedMip{
      this, "VertexSeedMIP", 2.0,
      "As SNDPFOBuilder's: MIPs a cluster needs to seed the vertex layer "
      "(the apex of the cones)"};
  Gaudi::Property<std::vector<std::string>> m_readouts{
      this, "Readouts", {"SiTargetHits", "SiPadHits", "MTCDetHits"},
      "Readout of each detector (SiTarget, SiPad, MTC), for the cell sizes"};
  Gaudi::Property<std::vector<double>> m_dcMoliere{
      this, "CriticalDistanceMoliere", {},
      "CLUE critical distance per detector in units of that detector's "
      "effective Moliere radius; overrides CriticalDistance when set"};
  Gaudi::Property<std::vector<double>> m_coneMinMoliere{
      this, "ConeMinRadiusMoliere", {},
      "ConeMinRadius in effective Moliere radii; overrides it when set"};
  Gaudi::Property<std::vector<double>> m_dc{
      this, "CriticalDistance", {10.0, 15.0, 40.0},
      "CLUE critical distance per detector (SiTarget, SiPad, MTC) [mm]"};
  Gaudi::Property<std::vector<double>> m_rhoc{
      this, "CriticalDensity", {0.02, 0.04, 0.2},
      "CLUE seed density per detector (SiTarget, SiPad, MTC) [GeV]"};
  Gaudi::Property<int> m_densityLayers{
      this, "DensitySiblingLayers", 2, "+- layers summed into the density"};
  Gaudi::Property<int> m_nearestHigherLayers{
      this, "NearestHigherLayers", 3,
      "+- layers searched for the nearest point of higher density"};
  Gaudi::Property<double> m_outlierDeltaFactor{
      this, "OutlierDeltaFactor", 2.0,
      "A point below the seed density further than this x dc from any denser "
      "one is an outlier; also the transverse window of the nearest-higher"};

  std::vector<std::unique_ptr<DataHandle<edm4hep::ClusterCollection>>>
      m_clusterHandles;
  std::unique_ptr<DataHandle<edm4hep::ParticleIDCollection>> m_inMuonPID;
  std::unique_ptr<DataHandle<edm4hep::ClusterCollection>> m_out;

  snd::clue::Params m_par;
  snd::cone::Params m_conePar;
  double m_rmEff[3] = {0.0, 0.0, 0.0};
  std::vector<double> m_depthX0, m_depthLambda;   // per layer of m_layerSeq
  std::unique_ptr<snd::CellSizes> m_cells;
  bool m_cone = false;
  bool m_coneMod = false;
  enum class Alg { ClueMod, CyberCluster, NuClue, Arbor, ArborHits, K4Clue, Points, Truth, Hybrid, Choose };
  Alg m_chA = Alg::NuClue, m_chB = Alg::NuClue;
  snd::nuclue::Params m_chNuParB;
  std::vector<int> m_chIndex;
  Alg m_hybA = Alg::NuClue, m_hybB = Alg::ClueMod;
  Alg m_alg = Alg::ClueMod;
  snd::cone::MergeParams m_mergePar;
  snd::arbor::Params m_arborPar;
  snd::nuclue::Params m_nuPar;
  mutable long m_onsetAxisCount = 0;
  mutable long m_hybEmCount = 0;
  mutable long m_taTracks = 0, m_taSplit = 0, m_taMerged = 0, m_taDup = 0, m_trailCount = 0;
  mutable long m_chRegions = 0, m_chEmRegions = 0, m_chSeparated = 0;
  mutable long m_nuMergedCount = 0, m_nuHaloCount = 0, m_nuWeakCount = 0, m_nuAxisCount = 0,
               m_nuAxisVetoCount = 0;
  std::unique_ptr<DataHandle<edm4hep::CalorimeterHitCollection>> m_outPoints, m_outEmpty;
  std::unique_ptr<DataHandle<edm4hep::ClusterCollection>> m_inK4Clue, m_inTruth;
  std::vector<std::unique_ptr<DataHandle<edm4hep::TrackCollection>>> m_trackHandles;
  double m_tanStereo = 0.0;
  std::vector<std::pair<double, std::pair<int, int>>> m_layerSeq;
  std::map<std::pair<int, int>, int> m_layerIndex;

  mutable long m_nEvents = 0;
  mutable long m_nPoints = 0;
  mutable long m_nOutliers = 0;
  mutable long m_nClusters = 0;
  mutable long m_nNoVertex = 0;
};

DECLARE_COMPONENT(SNDHadronicClusterer)
