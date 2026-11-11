#include "Gaudi/Algorithm.h"
#include "GaudiKernel/MsgStream.h"
#include "edm4hep/CalorimeterHitCollection.h"
#include "edm4hep/ClusterCollection.h"
#include "edm4hep/MCParticleCollection.h"
#include "edm4hep/ParticleIDCollection.h"
#include "edm4hep/RecoMCParticleLinkCollection.h"
#include "edm4hep/ReconstructedParticleCollection.h"
#include "podio/Frame.h"
#include "podio/ROOTReader.h"
#include "ROOT/RNTupleModel.hxx"
#include "ROOT/RNTupleWriter.hxx"
#include "TFile.h"

#include "SNDTruthLink.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// PFASummaryWriter — the SND-PFA output as flat RNTuples (ShipPFA.root), for
// the MOBO metrics and for analysis without podio.
//
//   EventPFA      one row per event: the truth the metrics compare against
//                 (neutrino, primary lepton, E_had,true, vertex, whether a
//                 muon candidate IS the primary muon) next to the PFASummary
//                 numbers of SNDPFOBuilder;
//   PFOs          one row per ReconstructedParticle, with its MC link;
//   LayerClusters one row per layer cluster (only if WriteClusters), with
//                 what claimed it: 0 nothing, 1 the chosen muon, 2 hadronic;
//   Clusters3D    one row per 3D cluster (HadronicClusters): its shape
//                 variables (SNDShowerShape.h) and its ClusterOnsets entry
//                 (columns onset_*), named as the metadata names them, with
//                 the MC particle that dominates its hits and its momentum.
//
// EventPFA also carries the direction error of the primary electron's
// shower in nu_e CC (e_cluster_found, e_dtheta_mrad: the angle between the
// axis of the most energetic 3D cluster the electron dominates and the true
// electron), which the MOBO objective dtheta_e_q68 is built from.
//
// And the direction of the SHOWER, i.e. of everything visible but the muon
// (the hadronic system, plus the electron in nu_e CC, plus the tau's visible
// daughters in nu_tau CC), with the missing p_T it leaves -- the two physics
// quantities a nu_tau selection leans on. In nu_tau CC with tau -> mu nu nu
// the tau's muon is THE muon of the event. The direction is estimated from
// the hits, per projection, as the energy-weighted mean of the vertex -> hit
// angles within ShowerDirWindow of the vertex (no fit: a multi-particle
// system has no single core), from five hit sets / vertices, and the PFOs':
//   hits       every hit, reco vertex: no clustering at all;
//   hits_tv    the same with the true vertex;
//   hitsmc_tv  every hit the true muon does not dominate, true vertex: the
//              ceiling of the hit method;
//   clu        the hits of the 3D clusters (HadronicClusters), reco vertex:
//              what the clustering keeps;
//   clu_tv     the same with the true vertex;
//   pfo        the summed momentum of the hadronic PFOs, i.e. SNDPFOBuilder's
//              own vertex -> energy-barycentre direction (phase 4.1, the
//              default) or the sum of its 3D-cluster PFOs.
// Hits of the muon's corridor keep their excess over one MIP (phase 4.1's
// corridor rule) in hits and clu. ptmiss_{hits,clu} = |p_T(mu) + p_T(shower)|
// with |p_shower| = E_had,reco; p_T is taken about the TRUE neutrino
// direction, which the vertex and the target position fix geometrically.
//
// In muonless nu_tau CC, td_* describe the tau's leading charged daughter:
// whether a 3D cluster is dominated by it (td_found, td_nclu = how many),
// the axis error of the most energetic one (td_dtheta_mrad), its purity and
// its share of the daughter's clustered energy (td_compl), and the true
// angle between the daughter and the rest of the shower (td_sep_mrad) --
// what decides whether the kink is visible to the clustering at all.
//
// Like EDM4HEP2RNTuple and SNDTruthClusterer it reads the input file with its
// own podio::ROOTReader instead of the event store: the truth lives in frame
// parameters (*ContribParticleIDs) and the PFASummary column names in the
// run metadata, and an algorithm under IOSvc can read neither. The event loop
// still runs through IOSvc, which only paces it.
//
// The truth is computed here, not in the reconstruction, with the same
// definitions as the validation scripts (Optimization/Analysis/pfa): E_had,true
// is the kinetic energy of the primary final-state hadrons (phase 1.5), the
// vertex is where the primaries start (the neutrino itself sits at z = 0),
// and a muon counts as found when a MuonCandidate's clusters are dominated by
// the primary muon (muon_perf.py).
// ---------------------------------------------------------------------------

namespace {

bool isNeutrino(int pdg) {
  pdg = std::abs(pdg);
  return pdg == 12 || pdg == 14 || pdg == 16;
}
bool isLepton(int pdg) {
  pdg = std::abs(pdg);
  return pdg == 11 || pdg == 13 || pdg == 15;
}
double norm(const edm4hep::Vector3d& v) {
  return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}
double norm(const edm4hep::Vector3f& v) {
  return std::sqrt(double(v.x) * v.x + double(v.y) * v.y + double(v.z) * v.z);
}

// Objects read back from a file have their collectionID assigned, so
// (collectionID, index) identifies them -- unlike inside the job that made
// them (see SNDPFOBuilder).
using Key = std::pair<uint32_t, int>;
Key keyOf(const podio::ObjectID& id) { return {id.collectionID, id.index}; }

// The shower-direction estimators of EventPFA (see the header).
const std::vector<std::string>& showerEstimators() {
  static const std::vector<std::string> e{"hits", "hits_tv", "hitsmc_tv",
                                          "clu", "clu_tv", "pfo"};
  return e;
}

template <typename T>
const T* getColl(const podio::Frame& frame, const std::string& name) {
  return dynamic_cast<const T*>(frame.get(name));
}

}  // namespace

class PFASummaryWriter : public Gaudi::Algorithm {
public:
  PFASummaryWriter(const std::string& name, ISvcLocator* svcLoc)
      : Gaudi::Algorithm(name, svcLoc) {}

  StatusCode initialize() override {
    StatusCode sc = Gaudi::Algorithm::initialize();
    if (sc.isFailure()) return sc;

    if (m_inputFile.value().empty() || m_outputFile.value().empty()) {
      error() << "[PFASummaryWriter] InputFile and OutputFile must be set."
              << endmsg;
      return StatusCode::FAILURE;
    }
    if (m_simCollections.value().size() != m_particleIDParams.value().size()) {
      error() << "[PFASummaryWriter] SimCollections and ParticleIDParameters "
                 "must have the same size." << endmsg;
      return StatusCode::FAILURE;
    }
    m_reader = std::make_unique<podio::ROOTReader>();
    m_reader->openFile(m_inputFile.value());
    m_nEntries = m_reader->getEntries("events");

    // The PFASummary column names, written by SNDPFOBuilder as run metadata.
    if (m_reader->getEntries("metadata") > 0) {
      const podio::Frame md(m_reader->readEntry("metadata", 0));
      auto names =
          md.getParameter<std::vector<std::string>>(m_summaryNamesKey.value());
      if (names.has_value()) m_summaryNames = names.value();
      auto sh = md.getParameter<std::vector<std::string>>(
          m_hadronicCollection.value() + "_shapeParameterNames");
      if (sh.has_value()) m_shapeNames = sh.value();
      auto on = md.getParameter<std::vector<std::string>>(
          m_onsetCollection.value() + "_shapeParameterNames");
      if (on.has_value()) m_onsetNames = on.value();
    }
    if (m_summaryNames.empty()) {
      error() << "[PFASummaryWriter] no '" << m_summaryNamesKey.value()
              << "' metadata in " << m_inputFile.value()
              << ": was it written by SNDPFOBuilder?" << endmsg;
      return StatusCode::FAILURE;
    }
    for (std::size_t i = 0; i < m_summaryNames.size(); ++i)
      m_summaryIndex[m_summaryNames[i]] = i;

    m_file.reset(TFile::Open(m_outputFile.value().c_str(), "RECREATE"));
    if (!m_file || m_file->IsZombie()) {
      error() << "[PFASummaryWriter] could not open " << m_outputFile.value()
              << endmsg;
      return StatusCode::FAILURE;
    }

    // --- EventPFA --------------------------------------------------------
    {
      auto model = ROOT::RNTupleModel::Create();
      m_ev.window_id = model->MakeField<int>("window_id");
      for (const char* n : {"flavour_true", "is_cc", "n_muon_cand",
                            "muon_matched", "p_mu_source", "flavour_reco",
                            "vtx_source", "e_cluster_found", "tau_decay",
                            "td_found", "td_nclu"})
        m_ev.ints[n] = model->MakeField<int>(n);
      for (const char* n : {"shw_true_tx", "shw_true_ty", "p_shw_true",
                            "ptmiss_true", "ptmiss_hits", "ptmiss_clu",
                            "td_dtheta_mrad", "td_purity", "td_compl",
                            "td_E_true", "td_sep_mrad"})
        m_ev.floats[n] = model->MakeField<float>(n);
      for (const auto& e : showerEstimators())
        for (const char* q : {"_tx", "_ty", "_dtheta_mrad"}) {
          const std::string n = "shw_" + e + q;
          m_ev.floats[n] = model->MakeField<float>(n);
        }
      for (const char* n :
           {"E_nu_true", "E_lep_true", "E_had_true", "vtx_true_x",
            "vtx_true_y", "vtx_true_z", "p_mu_true", "E_vis_nomu",
            "E_mu_dep_true", "p_mu_reco", "q_mu_reco", "E_had_reco_ecal",
            "E_had_reco_mtc", "E_had_reco", "E_nu_reco", "vtx_reco_x",
            "vtx_reco_y", "vtx_reco_z", "E_mu_sub", "E_had_layers",
            "e_dtheta_mrad", "e_E_true"})
        m_ev.floats[n] = model->MakeField<float>(n);
      m_wEvent = ROOT::RNTupleWriter::Append(std::move(model), "EventPFA",
                                             *m_file);
    }
    // --- PFOs ------------------------------------------------------------
    {
      auto model = ROOT::RNTupleModel::Create();
      m_pfo.window_id = model->MakeField<int>("window_id");
      for (const char* n : {"type", "pdg", "n_clusters", "n_tracks",
                            "mc_index", "mc_pdg"})
        m_pfo.ints[n] = model->MakeField<int>(n);
      for (const char* n : {"E", "px", "py", "pz", "mc_E", "mc_weight"})
        m_pfo.floats[n] = model->MakeField<float>(n);
      m_wPFO = ROOT::RNTupleWriter::Append(std::move(model), "PFOs", *m_file);
    }
    // --- LayerClusters ---------------------------------------------------
    if (m_writeClusters.value()) {
      auto model = ROOT::RNTupleModel::Create();
      m_clu.window_id = model->MakeField<int>("window_id");
      for (const char* n : {"det", "view", "layer", "nhits", "used_by"})
        m_clu.ints[n] = model->MakeField<int>(n);
      for (const char* n : {"E", "x", "y", "z", "width", "mips"})
        m_clu.floats[n] = model->MakeField<float>(n);
      m_wClu = ROOT::RNTupleWriter::Append(std::move(model), "LayerClusters",
                                           *m_file);
    }

    // --- Clusters3D ------------------------------------------------------
    if (!m_shapeNames.empty()) {
      auto model = ROOT::RNTupleModel::Create();
      m_c3.window_id = model->MakeField<int>("window_id");
      for (const char* n : {"index", "onset_class", "mc_index", "mc_pdg",
                            "is_primary_lepton"})
        m_c3.ints[n] = model->MakeField<int>(n);
      for (const char* n : {"E", "x", "y", "z", "mc_purity", "mc_px", "mc_py",
                            "mc_pz"})
        m_c3.floats[n] = model->MakeField<float>(n);
      for (const auto& n : m_shapeNames)
        if (!m_c3.floats.count(n) && !m_c3.ints.count(n))
          m_c3.floats[n] = model->MakeField<float>(n);
      for (const auto& n : m_onsetNames)
        m_c3.floats["onset_" + n] = model->MakeField<float>("onset_" + n);
      m_wC3 = ROOT::RNTupleWriter::Append(std::move(model), "Clusters3D",
                                          *m_file);
    }

    info() << "[PFASummaryWriter] " << m_inputFile.value() << " ("
           << m_nEntries << " frames, " << m_summaryNames.size()
           << " PFASummary values) -> " << m_outputFile.value() << endmsg;
    return StatusCode::SUCCESS;
  }

  StatusCode execute(const EventContext&) const override {
    if (m_iEvent >= m_nEntries) {
      warning() << "[PFASummaryWriter] the event loop went past the input "
                   "file's " << m_nEntries << " frames." << endmsg;
      ++m_iEvent;
      return StatusCode::SUCCESS;
    }
    const int window = static_cast<int>(m_iEvent);
    const podio::Frame frame(m_reader->readEntry("events", m_iEvent));
    ++m_iEvent;

    std::vector<std::pair<std::string, std::string>> spec;
    for (std::size_t i = 0; i < m_simCollections.value().size(); ++i)
      spec.emplace_back(m_simCollections.value()[i],
                        m_particleIDParams.value()[i]);
    const snd::TruthLink truth(frame, spec, m_mcCollection.value());
    const auto* mcs = truth.mcParticles();

    // --- truth -----------------------------------------------------------
    int nuPdg = 0, muIdx = -1, lepIndex = -1, tauDecay = 0, tdIdx = -1;
    double tdE = -1.0;
    double eNu = NAN, eLep = 0.0, eHadTrue = 0.0, pMuTrue = NAN;
    double vtx[3] = {NAN, NAN, NAN};
    double nuDir[3] = {0.0, 0.0, 1.0};
    bool isCC = false;
    if (mcs) {
      int lepIdx = -1;
      double lepE = -1.0;
      for (std::size_t i = 0; i < mcs->size(); ++i) {
        const auto p = (*mcs)[i];
        if (nuPdg == 0 && isNeutrino(p.getPDG())) {
          nuPdg = p.getPDG();
          eNu = p.getEnergy();
          const auto& m = p.getMomentum();
          if (const double n = norm(m); n > 0.0) {
            nuDir[0] = m.x / n; nuDir[1] = m.y / n; nuDir[2] = m.z / n;
          }
        }
        if (p.getGeneratorStatus() != 1) continue;
        if (std::isnan(vtx[0])) {
          const auto& v = p.getVertex();
          vtx[0] = v.x; vtx[1] = v.y; vtx[2] = v.z;
        }
        if (isLepton(p.getPDG())) {
          if (p.getEnergy() > lepE) { lepE = p.getEnergy(); lepIdx = int(i); }
          continue;
        }
        if (isNeutrino(p.getPDG())) continue;
        eHadTrue += std::max(0.0, double(p.getEnergy()) - p.getMass());
      }
      if (lepIdx >= 0) {
        isCC = true;
        lepIndex = lepIdx;
        eLep = lepE;
        const auto lep = (*mcs)[lepIdx];
        if (std::abs(lep.getPDG()) == 13) {
          muIdx = lepIdx;
        } else if (std::abs(lep.getPDG()) == 15 && lep.daughters_size() > 0) {
          // The tau decays in Geant4. tau_decay: 1 mu, 2 e, 3 one charged
          // hadron, 4 three or more.
          int nCharged = 0;
          for (const auto& d : lep.getDaughters()) {
            const int a = std::abs(d.getPDG());
            if (isNeutrino(a)) continue;
            if (a == 13) { muIdx = d.getObjectID().index; tauDecay = 1; }
            else if (a == 11) { if (tauDecay != 1) tauDecay = 2; }
            else if (d.getCharge() != 0.f) ++nCharged;
            // The leading charged visible daughter (muonless decays): the
            // kink a nu_tau selection looks for, if the clustering keeps it.
            if (a != 13 && d.getCharge() != 0.f && d.getEnergy() > tdE) {
              tdE = d.getEnergy();
              tdIdx = d.getObjectID().index;
            }
          }
          if (tauDecay == 1) tdIdx = -1;
          if (tauDecay == 0) tauDecay = nCharged >= 3 ? 4 : 3;
        }
        if (muIdx >= 0) pMuTrue = norm((*mcs)[muIdx].getMomentum());
      }
    }

    // The true shower: every visible final-state particle but the muon; the
    // tau stands in through its visible daughters.
    double pShw[3] = {0.0, 0.0, 0.0};
    if (mcs) {
      auto add = [&](const edm4hep::Vector3d& m) {
        pShw[0] += m.x; pShw[1] += m.y; pShw[2] += m.z;
      };
      for (std::size_t i = 0; i < mcs->size(); ++i) {
        const auto p = (*mcs)[i];
        if (p.getGeneratorStatus() != 1 || isNeutrino(p.getPDG())) continue;
        if (int(i) == lepIndex) {
          const int a = std::abs(p.getPDG());
          if (a == 13) continue;
          if (a == 15 && p.daughters_size() > 0) {
            for (const auto& d : p.getDaughters())
              if (!isNeutrino(d.getPDG()) && d.getObjectID().index != muIdx)
                add(d.getMomentum());
            continue;
          }
        }
        add(p.getMomentum());
      }
    }

    // Ceiling of phase 1.5 and the muon's own calibrated deposit: every hit,
    // split by whether the primary muon dominates it, with the e/h of
    // SNDPFOBuilder.
    double eVisNoMu = 0.0, eMuDep = 0.0;
    for (const auto& name : m_hitCollections.value()) {
      const auto* hits = getColl<edm4hep::CalorimeterHitCollection>(frame, name);
      if (!hits) continue;
      for (const auto& h : *hits) {
        const double k = (h.getType() / 10 == 2) ? m_eOverHMTC.value()
                                                 : m_eOverHECAL.value();
        const int idx = truth.hitTruth(h).first;
        ((muIdx >= 0 && idx == muIdx) ? eMuDep : eVisNoMu) +=
            k * h.getEnergy();
      }
    }

    // --- reconstruction --------------------------------------------------
    std::vector<float> summary;
    if (const auto* s = getColl<edm4hep::ParticleIDCollection>(
            frame, m_summaryCollection.value());
        s && s->size() > 0) {
      const auto pars = (*s)[0].getParameters();
      summary.assign(pars.begin(), pars.end());
    } else {
      ++m_nNoSummary;
    }
    auto val = [&](const std::string& n) -> double {
      auto it = m_summaryIndex.find(n);
      if (it == m_summaryIndex.end() || it->second >= summary.size())
        return NAN;
      return summary[it->second];
    };

    bool matched = false;
    std::set<Key> muonClusters;
    const auto* cands = getColl<edm4hep::ReconstructedParticleCollection>(
        frame, m_muonCollection.value());
    const int nCand = cands ? static_cast<int>(cands->size()) : 0;
    if (cands) {
      for (const auto& c : *cands) {
        std::map<int, double> acc;
        for (const auto& cl : c.getClusters())
          for (const auto& h : cl.getHits())
            for (const auto& [idx, e] : truth.cellTruth(h.getCellID()))
              acc[idx] += e;
        if (muIdx >= 0 && truth.dominantOf(acc).first == muIdx)
          matched = true;
      }
    }

    // The PFOs; their clusters say what claimed each layer cluster.
    std::set<Key> hadClusters;
    const auto* pfos = getColl<edm4hep::ReconstructedParticleCollection>(
        frame, m_pfoCollection.value());
    std::map<Key, std::pair<int, float>> linkOf;  // pfo -> (mc, w)
    if (const auto* links = getColl<edm4hep::RecoMCParticleLinkCollection>(
            frame, m_linkCollection.value())) {
      for (const auto& l : *links) {
        auto& best = linkOf[keyOf(l.getFrom().getObjectID())];
        if (best.second <= 0.f || l.getWeight() > best.second)
          best = {l.getTo().getObjectID().index, l.getWeight()};
      }
    }
    double pMuReco[3] = {NAN, NAN, NAN};
    double pHadPFO[3] = {0.0, 0.0, 0.0};  // sum of the hadronic PFOs
    std::set<Key> muonHits, showerHits;  // calo hits: the muon's corridor, the
                                         // 3D clusters'
    auto collectHits = [](const edm4hep::Cluster& c, std::set<Key>& out) {
      for (const auto& h : c.getHits()) out.insert(keyOf(h.getObjectID()));
      for (const auto& lc : c.getClusters())
        for (const auto& h : lc.getHits()) out.insert(keyOf(h.getObjectID()));
    };
    if (pfos) {
      for (const auto& p : *pfos) {
        const bool isMu = std::abs(p.getPDG()) == 13;
        if (isMu) {
          const auto& m = p.getMomentum();
          pMuReco[0] = m.x; pMuReco[1] = m.y; pMuReco[2] = m.z;
          for (const auto& cl : p.getClusters()) collectHits(cl, muonHits);
        } else if (p.getPDG() == 0) {
          const auto& m = p.getMomentum();
          pHadPFO[0] += m.x; pHadPFO[1] += m.y; pHadPFO[2] += m.z;
        }
        for (const auto& cl : p.getClusters())
          (isMu ? muonClusters : hadClusters).insert(keyOf(cl.getObjectID()));
        *m_pfo.window_id = window;
        *m_pfo.ints.at("type") = isMu ? 1 : 2;
        *m_pfo.ints.at("pdg") = p.getPDG();
        *m_pfo.ints.at("n_clusters") = static_cast<int>(p.clusters_size());
        *m_pfo.ints.at("n_tracks") = static_cast<int>(p.tracks_size());
        const auto& m = p.getMomentum();
        *m_pfo.floats.at("E") = p.getEnergy();
        *m_pfo.floats.at("px") = m.x;
        *m_pfo.floats.at("py") = m.y;
        *m_pfo.floats.at("pz") = m.z;
        int mcIdx = -1, mcPdg = 0;
        float mcE = NAN, w = 0.f;
        auto it = linkOf.find(keyOf(p.getObjectID()));
        if (it != linkOf.end() && mcs && it->second.first >= 0 &&
            it->second.first < static_cast<int>(mcs->size())) {
          mcIdx = it->second.first;
          w = it->second.second;
          mcPdg = (*mcs)[mcIdx].getPDG();
          mcE = (*mcs)[mcIdx].getEnergy();
        }
        *m_pfo.ints.at("mc_index") = mcIdx;
        *m_pfo.ints.at("mc_pdg") = mcPdg;
        *m_pfo.floats.at("mc_E") = mcE;
        *m_pfo.floats.at("mc_weight") = w;
        m_wPFO->Fill();
      }
    }

    if (m_wClu) {
      for (const auto& name : m_clusterCollections.value()) {
        const auto* clus = getColl<edm4hep::ClusterCollection>(frame, name);
        if (!clus) continue;
        for (const auto& cl : *clus) {
          const auto sp = cl.getShapeParameters();
          const auto& pos = cl.getPosition();
          const auto id = keyOf(cl.getObjectID());
          *m_clu.window_id = window;
          *m_clu.ints.at("det") = cl.getType() / 10;
          *m_clu.ints.at("view") = cl.getType() % 10;
          *m_clu.ints.at("layer") = sp.size() > 0 ? int(sp[0]) : -1;
          *m_clu.ints.at("nhits") = static_cast<int>(cl.hits_size());
          *m_clu.ints.at("used_by") = muonClusters.count(id) ? 1
                                      : hadClusters.count(id) ? 2 : 0;
          *m_clu.floats.at("E") = cl.getEnergy();
          *m_clu.floats.at("x") = pos.x;
          *m_clu.floats.at("y") = pos.y;
          *m_clu.floats.at("z") = pos.z;
          *m_clu.floats.at("width") = sp.size() > 2 ? sp[2] : NAN;
          *m_clu.floats.at("mips") = sp.size() > 4 ? sp[4] : NAN;
          m_wClu->Fill();
        }
      }
    }

    // --- 3D clusters: their truth, the Clusters3D rows, and the direction
    // of the primary electron's shower (nu_e CC) --------------------------
    int eFound = 0;
    double eDtheta = NAN, eEtrue = NAN;
    // The tau's leading charged daughter (td): its best cluster (the most
    // energetic one it dominates), how many it dominates, and the share of
    // its clustered energy the best one holds.
    int tdFound = 0, tdNClu = 0;
    double tdDtheta = NAN, tdPurity = NAN, tdBestE = -1.0, tdInBest = 0.0,
           tdClustered = 0.0;
    {
      const auto* had = getColl<edm4hep::ClusterCollection>(
          frame, m_hadronicCollection.value());
      const auto* ons = getColl<edm4hep::ClusterCollection>(
          frame, m_onsetCollection.value());
      const bool electron =
          mcs && lepIndex >= 0 && lepIndex < int(mcs->size()) &&
          std::abs((*mcs)[lepIndex].getPDG()) == 11;
      double eBest = -1.0;
      if (had) {
        for (std::size_t i = 0; i < had->size(); ++i) {
          const auto hc = (*had)[i];
          std::map<int, double> acc;
          for (const auto& lc : hc.getClusters())
            for (const auto& h : lc.getHits())
              for (const auto& [idx, e] : truth.cellTruth(h.getCellID()))
                acc[idx] += e;
          const auto [mcIdx, pur] = truth.dominantOf(acc);
          const bool mcOk = mcs && mcIdx >= 0 && mcIdx < int(mcs->size());
          const auto sp = hc.getShapeParameters();

          // The electron's shower: the most energetic cluster it dominates.
          // The axis is shapeParameters[4..6] (SNDShowerShape's fit).
          if (electron && mcIdx == lepIndex && sp.size() > 6 &&
              hc.getEnergy() > eBest) {
            const auto& p = (*mcs)[lepIndex].getMomentum();
            const double pn = std::sqrt(double(p.x) * p.x + double(p.y) * p.y +
                                        double(p.z) * p.z);
            const double an = std::sqrt(double(sp[4]) * sp[4] +
                                        double(sp[5]) * sp[5] +
                                        double(sp[6]) * sp[6]);
            if (pn > 0.0 && an > 0.0) {
              const double c = (p.x * sp[4] + p.y * sp[5] + p.z * sp[6]) /
                               (pn * an);
              eBest = hc.getEnergy();
              eFound = 1;
              eDtheta = 1e3 * std::acos(std::clamp(c, -1.0, 1.0));
              eEtrue = (*mcs)[lepIndex].getEnergy();
            }
          }

          if (tdIdx >= 0) {
            const auto it = acc.find(tdIdx);
            if (it != acc.end()) tdClustered += it->second;
            if (mcIdx == tdIdx) {
              ++tdNClu;
              if (sp.size() > 6 && hc.getEnergy() > tdBestE) {
                const auto& p = (*mcs)[tdIdx].getMomentum();
                const double pn = norm(p);
                const double an = std::sqrt(double(sp[4]) * sp[4] +
                                            double(sp[5]) * sp[5] +
                                            double(sp[6]) * sp[6]);
                if (pn > 0.0 && an > 0.0) {
                  const double c = (p.x * sp[4] + p.y * sp[5] + p.z * sp[6]) /
                                   (pn * an);
                  tdBestE = hc.getEnergy();
                  tdFound = 1;
                  tdDtheta = 1e3 * std::acos(std::clamp(c, -1.0, 1.0));
                  tdPurity = pur;
                  tdInBest = it->second;
                }
              }
            }
          }

          if (!m_wC3) continue;
          for (auto& [n, f] : m_c3.floats) *f = NAN;
          *m_c3.window_id = window;
          *m_c3.ints.at("index") = static_cast<int>(i);
          *m_c3.floats.at("E") = hc.getEnergy();
          const auto& pos = hc.getPosition();
          *m_c3.floats.at("x") = pos.x;
          *m_c3.floats.at("y") = pos.y;
          *m_c3.floats.at("z") = pos.z;
          *m_c3.ints.at("mc_index") = mcIdx;
          *m_c3.floats.at("mc_purity") = pur;
          *m_c3.ints.at("mc_pdg") = mcOk ? (*mcs)[mcIdx].getPDG() : 0;
          if (mcOk) {
            const auto& p = (*mcs)[mcIdx].getMomentum();
            *m_c3.floats.at("mc_px") = p.x;
            *m_c3.floats.at("mc_py") = p.y;
            *m_c3.floats.at("mc_pz") = p.z;
          }
          *m_c3.ints.at("is_primary_lepton") =
              (mcIdx >= 0 && mcIdx == lepIndex) ? 1 : 0;
          for (std::size_t k = 0; k < m_shapeNames.size() && k < sp.size(); ++k) {
            auto it = m_c3.floats.find(m_shapeNames[k]);
            if (it != m_c3.floats.end()) *it->second = sp[k];
          }
          *m_c3.ints.at("onset_class") = -1;
          if (ons && i < ons->size()) {
            const auto on = (*ons)[i];
            *m_c3.ints.at("onset_class") = on.getType();
            const auto op = on.getShapeParameters();
            for (std::size_t k = 0; k < m_onsetNames.size() && k < op.size(); ++k)
              *m_c3.floats.at("onset_" + m_onsetNames[k]) = op[k];
          }
          m_wC3->Fill();
        }
      }
    }

    // --- the shower direction and the missing p_T --------------------------
    if (const auto* had = getColl<edm4hep::ClusterCollection>(
            frame, m_hadronicCollection.value()))
      for (const auto& hc : *had) collectHits(hc, showerHits);
    struct WHit { double x, y, z, w; int det, view; bool mc_mu; Key key; };
    std::vector<WHit> allHits;
    for (const auto& name : m_hitCollections.value()) {
      const auto* hits = getColl<edm4hep::CalorimeterHitCollection>(frame, name);
      if (!hits) continue;
      for (const auto& h : *hits) {
        const int det = h.getType() / 10;
        const double k = det == 2 ? m_eOverHMTC.value() : m_eOverHECAL.value();
        const auto& p = h.getPosition();
        allHits.push_back({p.x, p.y, p.z, k * h.getEnergy(), det,
                           h.getType() % 10,
                           muIdx >= 0 && truth.hitTruth(h).first == muIdx,
                           keyOf(h.getObjectID())});
        // The muon's corridor: keep the excess over one MIP.
        if (muonHits.count(allHits.back().key)) {
          const double mips = h.getEnergyError();
          allHits.back().w *= mips > 1.0 ? 1.0 - 1.0 / mips : 0.0;
        }
      }
    }
    const double vtxReco[3] = {val("pfa_vtx_x"), val("pfa_vtx_y"),
                               val("pfa_vtx_z")};
    const double vtxSource = val("pfa_vtx_source");
    const bool haveVtxReco = std::isfinite(vtxSource) && vtxSource > 0.5 &&
                             std::isfinite(vtxReco[2]);
    // Per projection, the energy-weighted mean of the vertex -> hit angles.
    // x is measured by SiTarget X, the MTC U and V strips (x -+ y tan a, a
    // few degrees) and every 2D cell; y by SiTarget Y and the 2D cells.
    auto direction = [&](const double* v, auto&& use, double& tx,
                         double& ty) {
      double sx = 0, cx = 0, sy = 0, cy = 0;
      for (const auto& h : allHits) {
        const double dz = h.z - v[2];
        if (h.w <= 0.0 || dz < m_dirMinDz.value() ||
            dz > m_dirWindow.value() || !use(h))
          continue;
        const bool mx = h.view == 0 || h.view == 2 || (h.det == 2 && h.view == 1);
        const bool my = h.view == 2 || (h.det == 0 && h.view == 1);
        if (mx) {
          const double a = std::atan2(h.x - v[0], dz);
          sx += h.w * std::sin(a); cx += h.w * std::cos(a);
        }
        if (my) {
          const double a = std::atan2(h.y - v[1], dz);
          sy += h.w * std::sin(a); cy += h.w * std::cos(a);
        }
      }
      tx = cx > 0.0 ? sx / cx : NAN;
      ty = cy > 0.0 ? sy / cy : NAN;
    };
    const double pShwN = std::sqrt(pShw[0] * pShw[0] + pShw[1] * pShw[1] +
                                   pShw[2] * pShw[2]);
    auto dtheta = [&](double tx, double ty) {
      if (!std::isfinite(tx) || !std::isfinite(ty) || pShwN <= 0.0)
        return double(NAN);
      const double n = std::sqrt(tx * tx + ty * ty + 1.0);
      const double c = (pShw[0] * tx + pShw[1] * ty + pShw[2]) / (n * pShwN);
      return 1e3 * std::acos(std::clamp(c, -1.0, 1.0));
    };
    // |p_T(mu) + p_T(shower)| about the neutrino direction.
    auto ptmiss = [&](const double* pmu, const double* psh) {
      double s[3];
      for (int i = 0; i < 3; ++i) s[i] = (std::isfinite(pmu[0]) ? pmu[i] : 0.0) + psh[i];
      const double l = s[0] * nuDir[0] + s[1] * nuDir[1] + s[2] * nuDir[2];
      double t = 0.0;
      for (int i = 0; i < 3; ++i) t += (s[i] - l * nuDir[i]) * (s[i] - l * nuDir[i]);
      return std::sqrt(t);
    };
    const double eHadReco = val("pfa_E_had");
    auto pShower = [&](double tx, double ty, double* out) {
      const double n = std::sqrt(tx * tx + ty * ty + 1.0);
      out[0] = eHadReco * tx / n; out[1] = eHadReco * ty / n;
      out[2] = eHadReco / n;
    };
    const bool vtxTrueOk = std::isfinite(vtx[2]);
    std::map<std::string, std::pair<double, double>> est;
    for (const auto& e : showerEstimators()) est[e] = {NAN, NAN};
    auto all = [](const WHit&) { return true; };
    auto noMcMu = [](const WHit& h) { return !h.mc_mu; };
    auto clustered = [&](const WHit& h) { return showerHits.count(h.key) > 0; };
    if (haveVtxReco) {
      direction(vtxReco, all, est["hits"].first, est["hits"].second);
      direction(vtxReco, clustered, est["clu"].first, est["clu"].second);
    }
    if (vtxTrueOk) {
      direction(vtx, all, est["hits_tv"].first, est["hits_tv"].second);
      direction(vtx, noMcMu, est["hitsmc_tv"].first, est["hitsmc_tv"].second);
      direction(vtx, clustered, est["clu_tv"].first, est["clu_tv"].second);
    }
    if (haveVtxReco && pHadPFO[2] > 0.0)
      est["pfo"] = {pHadPFO[0] / pHadPFO[2], pHadPFO[1] / pHadPFO[2]};
    for (const auto& [e, t] : est) {
      *m_ev.floats.at("shw_" + e + "_tx") = t.first;
      *m_ev.floats.at("shw_" + e + "_ty") = t.second;
      *m_ev.floats.at("shw_" + e + "_dtheta_mrad") = dtheta(t.first, t.second);
    }
    {
      double pMuT[3] = {NAN, NAN, NAN};
      if (muIdx >= 0) {
        const auto& m = (*mcs)[muIdx].getMomentum();
        pMuT[0] = m.x; pMuT[1] = m.y; pMuT[2] = m.z;
      }
      *m_ev.floats.at("ptmiss_true") = ptmiss(pMuT, pShw);
      for (const char* e : {"hits", "clu"}) {
        const auto [tx, ty] = est[e];
        double ps[3];
        pShower(tx, ty, ps);
        *m_ev.floats.at(std::string("ptmiss_") + e) =
            std::isfinite(tx) && std::isfinite(ty) && std::isfinite(eHadReco)
                ? ptmiss(pMuReco, ps) : NAN;
      }
    }
    *m_ev.floats.at("shw_true_tx") = pShw[2] > 0.0 ? pShw[0] / pShw[2] : NAN;
    *m_ev.floats.at("shw_true_ty") = pShw[2] > 0.0 ? pShw[1] / pShw[2] : NAN;
    *m_ev.floats.at("p_shw_true") = pShwN;
    *m_ev.ints.at("tau_decay") = tauDecay;
    *m_ev.ints.at("td_found") = tdFound;
    *m_ev.ints.at("td_nclu") = tdNClu;
    *m_ev.floats.at("td_dtheta_mrad") = tdDtheta;
    *m_ev.floats.at("td_purity") = tdPurity;
    *m_ev.floats.at("td_compl") = tdClustered > 0.0 ? tdInBest / tdClustered : NAN;
    {
      // Truth: the daughter's energy and its angle to the rest of the shower.
      double sep = NAN, eTd = NAN;
      if (tdIdx >= 0 && mcs) {
        const auto& p = (*mcs)[tdIdx].getMomentum();
        eTd = (*mcs)[tdIdx].getEnergy();
        const double r[3] = {pShw[0] - p.x, pShw[1] - p.y, pShw[2] - p.z};
        const double rn = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        const double pn = norm(p);
        if (rn > 0.0 && pn > 0.0)
          sep = 1e3 * std::acos(std::clamp(
                          (r[0] * p.x + r[1] * p.y + r[2] * p.z) / (rn * pn),
                          -1.0, 1.0));
      }
      *m_ev.floats.at("td_E_true") = eTd;
      *m_ev.floats.at("td_sep_mrad") = sep;
    }

    // --- the event row ---------------------------------------------------
    *m_ev.window_id = window;
    *m_ev.ints.at("flavour_true") = nuPdg;
    *m_ev.ints.at("is_cc") = isCC ? 1 : 0;
    *m_ev.ints.at("n_muon_cand") = nCand;
    *m_ev.ints.at("muon_matched") = matched ? 1 : 0;
    auto asInt = [&](const std::string& n, int dflt) {
      const double v = val(n);
      return std::isnan(v) ? dflt : static_cast<int>(std::lround(v));
    };
    *m_ev.ints.at("p_mu_source") = asInt("pfa_p_mu_source", -1);
    *m_ev.ints.at("flavour_reco") = asInt("pfa_flavour", 0);
    *m_ev.ints.at("vtx_source") = asInt("pfa_vtx_source", -1);
    *m_ev.ints.at("e_cluster_found") = eFound;
    auto& f = m_ev.floats;
    *f.at("E_nu_true") = eNu;
    *f.at("E_lep_true") = eLep;
    *f.at("E_had_true") = eHadTrue;
    *f.at("vtx_true_x") = vtx[0];
    *f.at("vtx_true_y") = vtx[1];
    *f.at("vtx_true_z") = vtx[2];
    *f.at("p_mu_true") = pMuTrue;
    *f.at("E_vis_nomu") = eVisNoMu;
    *f.at("E_mu_dep_true") = eMuDep;
    *f.at("p_mu_reco") = val("pfa_p_mu");
    *f.at("q_mu_reco") = val("pfa_q_mu");
    *f.at("E_had_reco_ecal") = val("pfa_E_had_ecal");
    *f.at("E_had_reco_mtc") = val("pfa_E_had_mtc");
    *f.at("E_had_reco") = val("pfa_E_had");
    *f.at("E_nu_reco") = val("pfa_E_nu");
    *f.at("vtx_reco_x") = val("pfa_vtx_x");
    *f.at("vtx_reco_y") = val("pfa_vtx_y");
    *f.at("vtx_reco_z") = val("pfa_vtx_z");
    *f.at("E_mu_sub") = val("pfa_E_mu_sub");
    *f.at("E_had_layers") = val("pfa_E_had_layers");
    *f.at("e_dtheta_mrad") = eDtheta;
    *f.at("e_E_true") = eEtrue;
    m_wEvent->Fill();
    ++m_nWritten;
    return StatusCode::SUCCESS;
  }

  StatusCode finalize() override {
    // The writers must be gone before the file they append to.
    m_wEvent.reset();
    m_wPFO.reset();
    m_wClu.reset();
    m_wC3.reset();
    if (m_file) m_file->Close();
    info() << "[PFASummaryWriter] events written=" << m_nWritten
           << " without PFASummary=" << m_nNoSummary << endmsg;
    return Gaudi::Algorithm::finalize();
  }

private:
  struct Fields {
    std::shared_ptr<int> window_id;
    std::map<std::string, std::shared_ptr<int>> ints;
    std::map<std::string, std::shared_ptr<float>> floats;
  };

  Gaudi::Property<std::string> m_inputFile{
      this, "InputFile", "", "SND-PFA output (job6_pfa.py) to read"};
  Gaudi::Property<std::string> m_outputFile{
      this, "OutputFile", "ShipPFA.root", "RNTuple file to write"};
  Gaudi::Property<std::string> m_hadronicCollection{
      this, "HadronicClusters", "HadronicClusters",
      "3D clusters for the Clusters3D RNTuple (written if their shape names "
      "are in the metadata)"};
  Gaudi::Property<std::string> m_onsetCollection{
      this, "ClusterOnsets", "ClusterOnsets", "Their ClusterOnsetFinder entries"};
  Gaudi::Property<bool> m_writeClusters{
      this, "WriteClusters", false, "Also write the LayerClusters RNTuple"};
  Gaudi::Property<std::string> m_summaryCollection{
      this, "SummaryCollection", "PFASummary", ""};
  Gaudi::Property<std::string> m_summaryNamesKey{
      this, "SummaryNamesKey", "PFASummaryNames",
      "Run metadata entry with the PFASummary column names"};
  Gaudi::Property<std::string> m_muonCollection{
      this, "MuonCandidates", "MuonCandidates", ""};
  Gaudi::Property<std::string> m_pfoCollection{
      this, "PFOs", "ReconstructedParticles", ""};
  Gaudi::Property<std::string> m_linkCollection{
      this, "Links", "RecoMCParticleLinks", ""};
  Gaudi::Property<std::string> m_mcCollection{
      this, "MCParticles", "MCParticles", ""};
  Gaudi::Property<std::vector<std::string>> m_hitCollections{
      this, "HitCollections",
      {"SiTargetCaloHits", "SiPadCaloHits", "MTCSciFiCaloHits",
       "MTCScintCaloHits"},
      "Calibrated hits, for the truth ceiling E_vis_nomu"};
  Gaudi::Property<std::vector<std::string>> m_clusterCollections{
      this, "ClusterCollections",
      {"SiTargetLayerClusters", "SiPadLayerClusters", "MTCSciFiLayerClusters",
       "MTCScintLayerClusters"},
      "Layer clusters"};
  Gaudi::Property<std::vector<std::string>> m_simCollections{
      this, "SimCollections",
      {"SiTargetHitsWindowed", "SiPadHitsWindowed", "MTCSciFiHitsWindowed",
       "MTCScintHitsWindowed"},
      "Sim hits whose contributions carry the truth"};
  Gaudi::Property<std::vector<std::string>> m_particleIDParams{
      this, "ParticleIDParameters",
      {"SiTargetContribParticleIDs", "SiPadContribParticleIDs",
       "MTCSciFiContribParticleIDs", "MTCScintContribParticleIDs"},
      "Frame parameters with each contribution's MCParticle index"};
  Gaudi::Property<double> m_dirWindow{
      this, "ShowerDirWindow", 1000.0,
      "Hits up to this far downstream of the vertex enter the shower "
      "direction [mm]"};
  Gaudi::Property<double> m_dirMinDz{
      this, "ShowerDirMinDz", 1.0,
      "... and at least this far: the vertex plane itself has no angle [mm]"};
  Gaudi::Property<double> m_eOverHECAL{
      this, "EoverHECAL", 1.07546, "Same as SNDPFOBuilder"};
  Gaudi::Property<double> m_eOverHMTC{
      this, "EoverHMTC", 1.0, "Same as SNDPFOBuilder"};

  std::unique_ptr<podio::ROOTReader> m_reader;
  std::size_t m_nEntries = 0;
  mutable std::size_t m_iEvent = 0;
  std::vector<std::string> m_summaryNames;
  std::map<std::string, std::size_t> m_summaryIndex;

  std::unique_ptr<TFile> m_file;
  Fields m_ev, m_pfo, m_clu, m_c3;
  std::unique_ptr<ROOT::RNTupleWriter> m_wEvent, m_wPFO, m_wClu, m_wC3;
  std::vector<std::string> m_shapeNames, m_onsetNames;
  mutable long m_nWritten = 0;
  mutable long m_nNoSummary = 0;
};

DECLARE_COMPONENT(PFASummaryWriter)
