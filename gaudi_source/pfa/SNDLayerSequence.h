#pragma once

#include "SNDSamplingWeights.h"

#include "DD4hep/Detector.h"
#include "DD4hep/Readout.h"
#include "DD4hep/Segmentations.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

// ---------------------------------------------------------------------------
// The beam-ordered sequence of layers of SiTarget + SiPad + MTC, and the depth
// of each in radiation and interaction lengths.
//
// A layer is (detector, ordinal); its z is that of its most upstream sensitive
// plane. The depth is counted along the beam axis from 1 mm in front of the
// first layer, so it is the material a particle from the front crosses to
// reach each one. Shared by the PFA stages that measure showers in X0 and
// lambda_I instead of layers or millimetres, which mean something different
// in every geometry variant.
// ---------------------------------------------------------------------------

namespace snd {

struct LayerSequence {
  std::vector<std::pair<double, std::pair<int, int>>> seq;  // (z, (det, ord))
  std::map<std::pair<int, int>, int> index;                 // inverse of seq
  std::vector<double> depthX0, depthLambda;                 // per seq entry

  int indexOf(int det, int ordinal) const {
    auto it = index.find({det, ordinal});
    return it == index.end() ? -1 : it->second;
  }
  // Index of the last layer at or upstream of z (-1 if z is upstream of all).
  int indexAtZ(double z) const {
    int i = -1;
    for (std::size_t k = 0; k < seq.size() && seq[k].first <= z + 1e-6; ++k)
      i = static_cast<int>(k);
    return i;
  }
  double x0At(int i) const {
    return (i >= 0 && i < static_cast<int>(depthX0.size())) ? depthX0[i] : 0.0;
  }
  double lambdaAt(int i) const {
    return (i >= 0 && i < static_cast<int>(depthLambda.size())) ? depthLambda[i]
                                                                 : 0.0;
  }
};

// Needs the geometry loaded (gGeoManager set).
inline LayerSequence buildLayerSequence() {
  LayerSequence ls;
  std::map<std::pair<int, int>, double> zOfLayer;
  for (const auto& p : collectSensitivePlanes()) {
    const std::pair<int, int> key{p.det, p.layerOrdinal};
    auto it = zOfLayer.find(key);
    if (it == zOfLayer.end() || p.z < it->second) zOfLayer[key] = p.z;
  }
  for (const auto& [key, z] : zOfLayer) ls.seq.push_back({z, key});
  std::sort(ls.seq.begin(), ls.seq.end());
  for (std::size_t i = 0; i < ls.seq.size(); ++i)
    ls.index[ls.seq[i].second] = static_cast<int>(i);
  if (ls.seq.empty()) return ls;
  double x0 = 0.0, lam = 0.0;
  double zPrev = ls.seq.front().first - 1.0;
  for (const auto& [z, key] : ls.seq) {
    const auto [dx0, dl] = scanX0LambdaI(gGeoManager, zPrev, z);
    x0 += dx0; lam += dl; zPrev = z;
    ls.depthX0.push_back(x0);
    ls.depthLambda.push_back(lam);
  }
  return ls;
}

// Cell size along x and y of each detector's readout, per view, from the
// DD4hep segmentation itself (cellDimensions) rather than from constants:
// strips report one dimension, 2D cells two. Filled lazily from the first hit
// of each (detector, view), since a segmentation answers for a cellID.
class CellSizes {
public:
  explicit CellSizes(std::array<std::string, 3> readouts)
      : m_readouts(std::move(readouts)) {}

  // (size along x, size along y) [mm]; 0 for a direction the cell does not
  // measure. Returns {0, 0} if the readout cannot be asked.
  std::pair<double, double> of(int det, int view, uint64_t cellID) const {
    std::lock_guard<std::mutex> lock(m_mutex);
    auto it = m_cache.find({det, view});
    if (it != m_cache.end()) return it->second;
    std::pair<double, double> p{0.0, 0.0};
    if (det >= 0 && det < 3) {
      try {
        auto seg = dd4hep::Detector::getInstance()
                       .readout(m_readouts[det]).segmentation();
        const auto dims = seg.cellDimensions(cellID);
        const double toMm = 1.0 / dd4hep::mm;
        if (dims.size() >= 2) p = {dims[0] * toMm, dims[1] * toMm};
        else if (dims.size() == 1)
          p = (det == 0 && view == 1) ? std::make_pair(0.0, dims[0] * toMm)
                                      : std::make_pair(dims[0] * toMm, 0.0);
      } catch (...) {
      }
    }
    m_cache[{det, view}] = p;
    return p;
  }

  // Everything resolved so far, for a log line.
  std::map<std::pair<int, int>, std::pair<double, double>> known() const {
    std::lock_guard<std::mutex> lock(m_mutex);
    return m_cache;
  }

private:
  std::array<std::string, 3> m_readouts;
  mutable std::map<std::pair<int, int>, std::pair<double, double>> m_cache;
  mutable std::mutex m_mutex;
};

}  // namespace snd
