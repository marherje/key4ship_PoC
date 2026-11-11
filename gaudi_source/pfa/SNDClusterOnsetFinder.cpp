#include "Gaudi/Algorithm.h"
#include "GaudiKernel/MsgStream.h"
#include "k4FWCore/DataHandle.h"
#include "k4FWCore/MetadataUtils.h"
#include "podio/detail/OrderKey.h"
#include "edm4hep/ClusterCollection.h"
#include "edm4hep/TrackCollection.h"

#include "SNDClusterVertex.h"
#include "SNDLayerSequence.h"
#include "SNDSamplingWeights.h"
#include "SNDShowerShape.h"

#include "DD4hep/Detector.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// SNDClusterOnsetFinder — how each 3D cluster starts.
//
// A shower's start says what made it, which its body does not: an electron
// from the vertex starts on a track, a photon some radiation lengths away
// from anything, a neutral hadron a fraction of an interaction length away, a
// charged hadron at the end of a track; and an electron alone in the detector
// (the LDM recoil, nu-e elastic scattering) starts in an empty region, one
// from a nu_e CC interaction amid the hadrons. This algorithm writes, for
// every cluster of HadronicClusters and in the same order, one ClusterOnsets
// entry describing that start:
//
//   1. ONSET: the first of two consecutive layers whose core (hits within
//      CoreRadiusMoliere of the cluster axis, MIPs per view) holds DenseMIP or
//      more -- the dense-run rule of the SiW-ECAL test beam's showerOnset().
//      A cluster without one is MIP-like.
//   2. STEM: from the onset (or the first layer) upstream, layer by layer,
//      the hits of ANY layer cluster within StemWindowMoliere of the axis --
//      the incoming track may well sit in another cluster or in the muon
//      corridor. At most MaxLayerSkip empty layers are crossed, and nothing
//      upstream of the vertex is taken. The most upstream stem layer, or the
//      onset if there is no stem, is the START.
//   3. CONTEXT of the start: its depth in X0 and lambda_I from the vertex
//      (the PFO builder's VertexMode "clusters" vertex, SNDClusterVertex.h),
//      the axis's distance from the vertex, the energy of other clusters'
//      hits and the number of other starts nearby, and how close the nearest
//      reconstructed track ending in front of it comes.
//
// Every distance is in effective Moliere radii of the local stack and every
// depth in X0 or lambda_I, both computed from the geometry: what the
// thresholds mean then does not move with the MOBO variants.
//
// The class written as the Cluster type is a coarse reading of those
// numbers, in this order of precedence:
//   0 none       no onset: MIP-like
//   4 detached   no stem, no track, and the start DetachedGapX0 or more from
//                the vertex with at least one layer in between: a neutral
//                particle (photon, neutron, K0L)
//   3 traversed  a stem of two layers or more, or a track ends at the start
//   1 populated  other activity around the start (PopulatedEnvGeV, or another
//                shower with an onset starting nearby, no later than this one)
//   2 isolated   none of the above
// The numbers themselves are what a selection or a classifier should use.
//
// Output: ClusterOnsets, an edm4hep::Cluster per 3D cluster: type = class,
// position = start point on the axis, energy = the 3D cluster's, hits = the
// stem's, clusters = the 3D cluster itself; shapeParameters as named in the
// metadata entry ClusterOnsets_shapeParameterNames.
//
// Measured on guns and 2000 GENIE events before it was written
// (2026-10-21): the start is where EM and hadronic showers differ most (gap
// and impact parameter to the vertex, AUC 0.82-0.93), while the energy of the
// first planes barely separates electrons from photons, because 1 X0 of
// tungsten in front of every silicon plane lets the electron shower before it
// is first seen.
// ---------------------------------------------------------------------------

namespace {

using Key = podio::detail::OrderKey;

template <typename T>
Key keyOf(const T& obj) {
  return podio::detail::getOrderKey(obj);
}

const std::vector<std::string> kNames = {
    "onset_found", "onset_X0", "start_X0", "start_lambda",
    "n_stem_layers", "stem_X0", "stem_mip_first", "stem_mip_mean",
    "start_mip", "vertex_found", "gap_X0", "gap_lambda", "ip_vertex_RM",
    "E_env", "n_starts_near", "track_dist_RM", "n_tracks_in",
    "start_layer", "start_from_arbor_root"};

enum OnsetClass { kNone = 0, kPopulated = 1, kIsolated = 2, kTraversed = 3,
                  kDetached = 4 };

}  // namespace

class SNDClusterOnsetFinder : public Gaudi::Algorithm {
public:
  SNDClusterOnsetFinder(const std::string& name, ISvcLocator* svcLoc)
      : Gaudi::Algorithm(name, svcLoc) {}

  StatusCode initialize() override {
    StatusCode sc = Gaudi::Algorithm::initialize();
    if (sc.isFailure()) return sc;

    m_inHad = std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
        m_hadronicClusters.value(), Gaudi::DataHandle::Reader, this);
    for (const auto& c : m_clusterCollections.value())
      m_layerHandles.push_back(
          std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
              c, Gaudi::DataHandle::Reader, this));
    for (const auto& c : m_trackCollections.value())
      m_trackHandles.push_back(
          std::make_unique<DataHandle<edm4hep::TrackCollection>>(
              c, Gaudi::DataHandle::Reader, this));
    m_out = std::make_unique<DataHandle<edm4hep::ClusterCollection>>(
        m_outputCollection.value(), Gaudi::DataHandle::Writer, this);
    if (m_layerHandles.empty() || m_readouts.value().size() != 3) {
      error() << "[SNDClusterOnsetFinder] ClusterCollections must be set and "
                 "Readouts needs one name per detector." << endmsg;
      return StatusCode::FAILURE;
    }

    auto& detector = dd4hep::Detector::getInstance();
    if (detector.state() != dd4hep::Detector::READY) {
      if (m_compactFile.value().empty()) {
        error() << "[SNDClusterOnsetFinder] no geometry loaded and "
                   "CompactFile empty." << endmsg;
        return StatusCode::FAILURE;
      }
      detector.fromXML(m_compactFile.value());
    }
    m_ls = snd::buildLayerSequence();
    if (m_ls.seq.empty()) return StatusCode::FAILURE;
    for (const auto& [det, r] :
         snd::detectorMoliereMm(snd::collectSensitivePlanes()))
      if (det >= 0 && det < 3) m_rm[det] = r;
    m_cells = std::make_unique<snd::CellSizes>(std::array<std::string, 3>{
        m_readouts.value()[0], m_readouts.value()[1], m_readouts.value()[2]});
    m_tanStereo = std::tan(m_mtcStereoDeg.value() * M_PI / 180.0);

    k4FWCore::putParameter(m_outputCollection.value() + "_shapeParameterNames",
                           kNames, this);
    // Where SNDHadronicClusterer writes the Arbor root: after its 9 own
    // parameters and SNDShowerShape's variables (see its metadata entry).
    m_rootIndex = 9 + static_cast<int>(snd::shape::names().size());
    info() << "[SNDClusterOnsetFinder] " << m_ls.seq.size()
           << " layers; R_M,eff = (" << m_rm[0] << ", " << m_rm[1] << ", "
           << m_rm[2] << ") mm; DenseMIP=" << m_denseMip.value()
           << " core " << m_coreRm.value() << " R_M, stem window "
           << m_stemRm.value() << " R_M" << endmsg;
    return sc;
  }

  StatusCode execute(const EventContext&) const override {
    auto out = std::make_unique<edm4hep::ClusterCollection>();
    const auto* had = m_inHad->get();

    // Every layer cluster, for the vertex, and its hits by layer, for the
    // stem and the environment.
    struct Clu {
      edm4hep::Cluster cluster;
      int det = 0, view = 0, layer = 0;
      double z = 0.0, mips = 0.0;
    };
    struct H {
      snd::shape::Hit hit;
      Key owner;
      edm4hep::CalorimeterHit edm;
    };
    std::vector<Clu> all;
    std::map<int, std::vector<H>> hitsByLayer;
    for (const auto& handle : m_layerHandles) {
      const auto* coll = handle->get();
      if (!coll) continue;
      for (const auto& cl : *coll) {
        const auto sp = cl.getShapeParameters();
        if (sp.size() < 5) continue;
        Clu c{cl, cl.getType() / 10, cl.getType() % 10,
              static_cast<int>(sp[0]), sp[3], sp[4]};
        all.push_back(c);
        const int li = m_ls.indexOf(c.det, c.layer);
        if (li < 0) continue;
        for (const auto& h : cl.getHits()) {
          const auto [px, py] = m_cells->of(c.det, c.view, h.getCellID());
          const auto& p = h.getPosition();
          hitsByLayer[li].push_back(
              {{c.det, c.view, li, p.x, p.y, p.z, h.getEnergy(),
                h.getEnergyError(), px, py},
               keyOf(cl), h});
        }
      }
    }
    const snd::Vtx vtx = snd::vertexFromClusters(
        all, m_ls.seq, m_ls.index, m_vertexSeedMip.value(), m_tanStereo);
    const int vtxLayer = vtx.ok ? m_ls.indexAtZ(vtx.z + 1e-3) : -1;

    // Track paths (z, x, y) from their fitted states.
    std::vector<std::vector<std::array<double, 3>>> tracks;
    for (const auto& handle : m_trackHandles) {
      const auto* coll = handle->get();
      if (!coll) continue;
      for (const auto& t : *coll) {
        std::vector<std::array<double, 3>> path;
        for (const auto& st : t.getTrackStates()) {
          if (st.location != edm4hep::TrackState::AtOther) continue;
          const auto& rp = st.referencePoint;
          path.push_back({rp.z, rp.x, rp.y});
        }
        std::sort(path.begin(), path.end());
        if (path.size() >= 2) tracks.push_back(std::move(path));
      }
    }

    std::vector<snd::shape::Meas> qs;
    auto within = [&](const snd::shape::Hit& h, const snd::shape::Axis& ax,
                      double radiusRm) {
      snd::shape::measurementsOf(h, m_tanStereo, qs);
      bool any = false;
      for (const auto& q : qs) {
        if (q.pitch > m_rm[h.det]) continue;     // cannot place it
        any = true;
        if (std::abs(snd::shape::residual(q, ax, h.z)) > radiusRm * m_rm[h.det])
          return false;
      }
      return any;
    };

    struct Start {
      double x = 0.0, y = 0.0, z = 0.0;
      int layer = -1;
      double rm = 1.0;
    };
    std::vector<Start> starts;
    std::vector<std::vector<double>> feats;
    std::vector<std::vector<edm4hep::CalorimeterHit>> stemHits;
    std::vector<snd::shape::Axis> axes;
    std::vector<std::set<Key>> owns;

    if (had) {
      for (const auto& hc : *had) {
        std::vector<double> f(kNames.size(),
                              std::numeric_limits<double>::quiet_NaN());
        const auto sp = hc.getShapeParameters();
        const auto& cp = hc.getPosition();
        snd::shape::Axis ax;
        ax.ok = true;
        ax.z0 = cp.z; ax.x0 = cp.x; ax.y0 = cp.y;
        if (sp.size() > 6 && sp[6] > 0.0) {
          ax.tx = sp[4] / sp[6];
          ax.ty = sp[5] / sp[6];
        }
        // Arbor on hits (SNDHadronicClusterer, Algorithm = arborhits) gives
        // the shower's root and trunk: the axis then starts at the root and
        // follows the trunk, which is the shower's initial direction.
        int rootLayer = -1;
        if (m_useArborRoot.value() && m_rootIndex >= 0 &&
            static_cast<int>(sp.size()) > m_rootIndex + 4 &&
            std::isfinite(sp[m_rootIndex])) {
          const double rz = sp[m_rootIndex];
          const double rx = sp[m_rootIndex + 1], ry = sp[m_rootIndex + 2];
          const double tx = sp[m_rootIndex + 3], ty = sp[m_rootIndex + 4];
          const double x0 = std::isfinite(rx) ? rx : ax.xAt(rz);
          const double y0 = std::isfinite(ry) ? ry : ax.yAt(rz);
          if (std::isfinite(tx)) ax.tx = tx;
          if (std::isfinite(ty)) ax.ty = ty;
          ax.z0 = rz; ax.x0 = x0; ax.y0 = y0;
          rootLayer = m_ls.indexAtZ(rz + 1e-3);
        }
        std::set<Key> own;
        std::map<int, std::pair<double, std::set<int>>> core;  // layer -> MIPs, views
        int firstLayer = std::numeric_limits<int>::max();
        for (const auto& m : hc.getClusters()) {
          own.insert(keyOf(m));
          const auto msp = m.getShapeParameters();
          if (msp.empty()) continue;
          const int det = m.getType() / 10, view = m.getType() % 10;
          const int li = m_ls.indexOf(det, static_cast<int>(msp[0]));
          if (li < 0) continue;
          firstLayer = std::min(firstLayer, li);
          auto& c = core[li];
          c.second.insert(view);
          for (const auto& h : m.getHits()) {
            const auto [px, py] = m_cells->of(det, view, h.getCellID());
            const auto& p = h.getPosition();
            snd::shape::Hit sh{det, view, li, p.x, p.y, p.z, h.getEnergy(),
                               h.getEnergyError(), px, py};
            if (within(sh, ax, m_coreRm.value())) c.first += sh.mips;
          }
        }
        if (core.empty()) {
          starts.push_back({});
          feats.push_back(f);
          stemHits.push_back({});
          axes.push_back(ax);
          owns.push_back(own);
          continue;
        }

        // 1. onset
        int onset = -1;
        for (auto it = core.begin(); it != core.end(); ++it) {
          auto nx = std::next(it);
          if (nx == core.end()) break;
          if (nx->first != it->first + 1) continue;
          const double a = it->second.first /
                           std::max<std::size_t>(1, it->second.second.size());
          const double b = nx->second.first /
                           std::max<std::size_t>(1, nx->second.second.size());
          if (a >= m_denseMip.value() && b >= m_denseMip.value()) {
            onset = it->first;
            break;
          }
        }
        const int ref = onset >= 0 ? onset : firstLayer;

        // 2. stem, upstream of ref
        std::vector<std::pair<int, double>> stemLayers;   // (layer, MIPs/view)
        std::vector<edm4hep::CalorimeterHit> stem;
        int miss = 0;
        for (int l = ref - 1; l >= 0; --l) {
          if (vtxLayer >= 0 && l < vtxLayer) break;
          double mips = 0.0;
          std::set<int> views;
          std::vector<edm4hep::CalorimeterHit> here;
          auto it = hitsByLayer.find(l);
          if (it != hitsByLayer.end())
            for (const auto& h : it->second)
              if (within(h.hit, ax, m_stemRm.value())) {
                mips += h.hit.mips;
                views.insert(h.hit.view);
                here.push_back(h.edm);
              }
          if (mips >= m_stemMinMip.value()) {
            stemLayers.push_back(
                {l, mips / std::max<std::size_t>(1, views.size())});
            stem.insert(stem.end(), here.begin(), here.end());
            miss = 0;
          } else if (++miss > m_maxLayerSkip.value()) {
            break;
          }
        }
        int startLayer = stemLayers.empty() ? ref : stemLayers.back().first;
        const bool fromRoot = rootLayer >= 0 && rootLayer < startLayer;
        if (fromRoot) startLayer = rootLayer;
        const double zStart = m_ls.seq[startLayer].first;
        Start st{ax.xAt(zStart), ax.yAt(zStart), zStart, startLayer,
                 m_rm[m_ls.seq[startLayer].second.first]};

        f[0] = onset >= 0 ? 1.0 : 0.0;
        f[1] = onset >= 0 ? m_ls.x0At(onset) - m_ls.x0At(firstLayer) : f[1];
        f[2] = m_ls.x0At(startLayer);
        f[3] = m_ls.lambdaAt(startLayer);
        f[4] = static_cast<double>(stemLayers.size());
        f[5] = stemLayers.empty() ? 0.0 : m_ls.x0At(ref) - m_ls.x0At(startLayer);
        if (!stemLayers.empty()) {
          double s = 0.0, sFirst = 0.0;
          int nFirst = 0;
          for (std::size_t i = 0; i < stemLayers.size(); ++i) {
            s += stemLayers[i].second;
            // the most upstream layers are at the back of the list
            if (i + 3 >= stemLayers.size()) { sFirst += stemLayers[i].second; ++nFirst; }
          }
          f[6] = sFirst / nFirst;
          f[7] = s / stemLayers.size();
        }
        // MIPs per view in the start layer, within the stem window
        {
          double mips = 0.0;
          std::set<int> views;
          auto it = hitsByLayer.find(startLayer);
          if (it != hitsByLayer.end())
            for (const auto& h : it->second)
              if (within(h.hit, ax, m_stemRm.value())) {
                mips += h.hit.mips;
                views.insert(h.hit.view);
              }
          if (!views.empty()) f[8] = mips / views.size();
        }
        // 3. vertex
        f[9] = vtx.ok ? 1.0 : 0.0;
        if (vtx.ok) {
          f[10] = m_ls.x0At(startLayer) - m_ls.x0At(vtxLayer);
          f[11] = m_ls.lambdaAt(startLayer) - m_ls.lambdaAt(vtxLayer);
          f[12] = std::hypot(ax.xAt(vtx.z) - vtx.x, ax.yAt(vtx.z) - vtx.y) /
                  st.rm;
        }
        // nearest track ending in front of the start: its position at the
        // start, extrapolated straight from its last two states upstream of
        // it, if its last state lies within TrackLookbackLayers of the start
        {
          const int lbLayer = std::max(0, startLayer - m_trackLookback.value());
          const double zLb = m_ls.seq[lbLayer].first - 1.0;
          double best = std::numeric_limits<double>::infinity();
          int nIn = 0;
          for (const auto& path : tracks) {
            int k = -1;
            for (std::size_t i = 0; i < path.size(); ++i)
              if (path[i][0] < zStart - 1e-3) k = static_cast<int>(i);
            if (k < 1 || path[k][0] < zLb) continue;
            const auto& a = path[k - 1];
            const auto& b = path[k];
            const double dz = b[0] - a[0];
            if (dz <= 0.0) continue;
            const double t = (zStart - b[0]) / dz;
            const double x = b[1] + t * (b[1] - a[1]);
            const double y = b[2] + t * (b[2] - a[2]);
            const double d = std::hypot(x - st.x, y - st.y) / st.rm;
            best = std::min(best, d);
            if (d < m_trackRm.value()) ++nIn;
          }
          f[15] = std::isfinite(best) ? best : -1.0;
          f[16] = nIn;
        }
        f[17] = startLayer;
        f[18] = fromRoot ? 1.0 : 0.0;
        starts.push_back(st);
        feats.push_back(f);
        stemHits.push_back(std::move(stem));
        axes.push_back(ax);
        owns.push_back(std::move(own));
      }
    }

    // environment, once every start is known
    for (std::size_t i = 0; i < starts.size(); ++i) {
      const auto& st = starts[i];
      if (st.layer < 0) continue;
      // The window is a depth, not a layer count: three layers are 3 X0 of
      // the baseline SiTarget but 7 X0 of a variant with 8 mm of tungsten,
      // enough to take in the shower's own halo.
      const double d0 = m_ls.x0At(st.layer);
      double eEnv = 0.0;
      for (const auto& [l, hl] : hitsByLayer) {
        if (std::abs(m_ls.x0At(l) - d0) > m_envDepthX0.value()) continue;
        const auto it = &hl;
        for (const auto& h : *it)
          if (!owns[i].count(h.owner) && within(h.hit, axes[i], m_envRm.value()))
            eEnv += h.hit.energy;
      }
      // Other showers starting nearby: only those with an onset of their own
      // and starting no later than this one -- the pieces the clustering
      // splits off a shower's halo have neither, and are not a second
      // particle.
      int near = 0;
      for (std::size_t j = 0; j < starts.size(); ++j) {
        if (j == i || starts[j].layer < 0) continue;
        if (!(feats[j][0] > 0.5) || starts[j].layer > st.layer) continue;
        if (d0 - m_ls.x0At(starts[j].layer) > m_envDepthX0.value()) continue;
        if (std::hypot(starts[j].x - st.x, starts[j].y - st.y) <
            m_envRm.value() * st.rm)
          ++near;
      }
      feats[i][13] = eEnv;
      feats[i][14] = near;
    }

    if (had) {
      std::size_t i = 0;
      for (const auto& hc : *had) {
        const auto& f = feats[i];
        const auto& st = starts[i];
        int cls = kIsolated;
        const bool track = f[16] > 0;
        if (!(f[0] > 0.5)) cls = kNone;
        // Detached needs the gap to be SEEN: DetachedGapX0 or more, and at
        // least one layer between the vertex layer and the start -- with
        // 2.3 X0 per layer, the next layer is already "2 X0 away".
        else if (f[4] == 0 && !track && f[9] > 0.5 &&
                 f[10] >= m_detachedGapX0.value() &&
                 st.layer - vtxLayer >= 2) cls = kDetached;
        else if (f[4] >= 2 || track) cls = kTraversed;
        else if (f[13] >= m_populatedEnvGeV.value() || f[14] > 0) cls = kPopulated;
        ++m_nClass[cls];

        auto c = out->create();
        c.setType(cls);
        c.setEnergy(hc.getEnergy());
        c.setPosition({static_cast<float>(st.x), static_cast<float>(st.y),
                       static_cast<float>(st.z)});
        for (double v : f) c.addToShapeParameters(static_cast<float>(v));
        for (const auto& h : stemHits[i]) c.addToHits(h);
        c.addToClusters(hc);
        ++i;
      }
    }
    ++m_nEvents;
    m_out->put(std::move(out));
    return StatusCode::SUCCESS;
  }

  StatusCode finalize() override {
    static const char* kClassNames[] = {"none", "populated", "isolated",
                                        "traversed", "detached"};
    long n = 0;
    for (long c : m_nClass) n += c;
    info() << "[SNDClusterOnsetFinder] " << m_nEvents << " events, " << n
           << " clusters:";
    for (int k = 0; k < 5; ++k)
      info() << " " << kClassNames[k] << " " << m_nClass[k];
    info() << endmsg;
    return Gaudi::Algorithm::finalize();
  }

private:
  Gaudi::Property<std::string> m_hadronicClusters{
      this, "HadronicClusters", "HadronicClusters", "3D clusters to describe"};
  Gaudi::Property<std::vector<std::string>> m_clusterCollections{
      this, "ClusterCollections", {}, "Layer cluster collections"};
  Gaudi::Property<std::vector<std::string>> m_trackCollections{
      this, "TrackCollections",
      {"SiTargetTracks", "SiPadTracks", "MTCTracks", "GlobalTracks"},
      "Tracks that may end at a cluster's start"};
  Gaudi::Property<std::string> m_outputCollection{
      this, "OutputCollection", "ClusterOnsets", "One onset per 3D cluster"};
  Gaudi::Property<std::vector<std::string>> m_readouts{
      this, "Readouts", {"SiTargetHits", "SiPadHits", "MTCDetHits"},
      "Readout of each detector (SiTarget, SiPad, MTC), for the cell sizes"};
  Gaudi::Property<std::string> m_compactFile{
      this, "CompactFile", "",
      "Compact for the geometry; only read if none is loaded"};
  Gaudi::Property<double> m_mtcStereoDeg{
      this, "MTCStereoAngleDeg", 5.0, "SciFi stereo angle [deg]"};
  Gaudi::Property<double> m_vertexSeedMip{
      this, "VertexSeedMIP", 2.0,
      "As SNDPFOBuilder's: MIPs a cluster needs to seed the vertex layer"};
  Gaudi::Property<double> m_denseMip{
      this, "DenseMIP", 3.0,
      "MIPs per view a layer's core needs to count as dense (onset)"};
  Gaudi::Property<double> m_coreRm{
      this, "CoreRadiusMoliere", 1.0, "Core radius for the onset [R_M]"};
  Gaudi::Property<double> m_stemRm{
      this, "StemWindowMoliere", 0.3, "Stem search window around the axis [R_M]"};
  Gaudi::Property<double> m_stemMinMip{
      this, "StemMinMIP", 0.5, "MIPs a layer needs in the window to be stem"};
  Gaudi::Property<int> m_maxLayerSkip{
      this, "MaxLayerSkip", 2, "Empty layers the stem may cross"};
  Gaudi::Property<double> m_envRm{
      this, "EnvRadiusMoliere", 3.0, "Environment radius around the start [R_M]"};
  Gaudi::Property<double> m_envDepthX0{
      this, "EnvDepthX0", 3.0,
      "+- depth of the environment around the start [X0]"};
  Gaudi::Property<double> m_trackRm{
      this, "TrackWindowMoliere", 1.0,
      "A track ending this close to the start [R_M] feeds it"};
  Gaudi::Property<int> m_trackLookback{
      this, "TrackLookbackLayers", 3,
      "A track's last state upstream of the start must be within this many "
      "layers of it"};
  Gaudi::Property<double> m_detachedGapX0{
      this, "DetachedGapX0", 2.0,
      "Start-to-vertex depth for an unfed start to count as detached [X0]"};
  Gaudi::Property<bool> m_useArborRoot{
      this, "UseArborRoot", true,
      "Start from the Arbor root and trunk when the 3D clusters carry them "
      "(Algorithm = arborhits)"};
  Gaudi::Property<double> m_populatedEnvGeV{
      this, "PopulatedEnvGeV", 0.2,
      "Energy of other clusters around the start that makes it populated"};

  std::unique_ptr<DataHandle<edm4hep::ClusterCollection>> m_inHad;
  std::vector<std::unique_ptr<DataHandle<edm4hep::ClusterCollection>>>
      m_layerHandles;
  std::vector<std::unique_ptr<DataHandle<edm4hep::TrackCollection>>>
      m_trackHandles;
  std::unique_ptr<DataHandle<edm4hep::ClusterCollection>> m_out;

  snd::LayerSequence m_ls;
  double m_rm[3] = {1.0, 1.0, 1.0};
  double m_tanStereo = 0.0;
  std::unique_ptr<snd::CellSizes> m_cells;

  int m_rootIndex = -1;
  mutable long m_nEvents = 0;
  mutable long m_nClass[5] = {0, 0, 0, 0, 0};
};

DECLARE_COMPONENT(SNDClusterOnsetFinder)
