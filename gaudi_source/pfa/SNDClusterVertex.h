#pragma once

#include "edm4hep/Cluster.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

// ---------------------------------------------------------------------------
// The interaction vertex from the layer clusters (VertexMode "clusters").
//
// Shared by SNDPFOBuilder, which reports it, and SNDHadronicClusterer, whose
// cone linking needs it as the apex of its cones: both have to see the same
// vertex, or the cones would point somewhere the PFO builder does not.
//
// The vertex layer is the most upstream layer holding a cluster above
// seedMip, followed by activity in at least two of the three layers after it
// -- a single hard scatter or a noise hit has no such follow-up, an
// interaction does.
//
// CluVec holds objects with fields cluster (edm4hep::Cluster), det, view,
// layer, z and mips, as SNDPFOBuilder and SNDHadronicClusterer build them.
// layerSeq is the beam-ordered (z, (det, ordinal)) sequence and layerIndex
// its inverse.
// ---------------------------------------------------------------------------

namespace snd {

struct Vtx {
  bool   ok = false;
  double x = 0.0, y = 0.0, z = 0.0;
};

template <typename CluVec>
Vtx vertexFromClusters(
    const CluVec& clus,
    const std::vector<std::pair<double, std::pair<int, int>>>& layerSeq,
    const std::map<std::pair<int, int>, int>& layerIndex, double seedMip,
    double tanStereo) {
  Vtx v;
  const int n = static_cast<int>(layerSeq.size());
  std::vector<double> maxMip(n, 0.0);
  std::vector<bool> active(n, false);
  for (const auto& c : clus) {
    auto it = layerIndex.find({c.det, c.layer});
    if (it == layerIndex.end()) continue;
    active[it->second] = true;
    maxMip[it->second] = std::max(maxMip[it->second], c.mips);
  }
  int seed = -1;
  for (int i = 0; i < n && seed < 0; ++i) {
    if (maxMip[i] < seedMip) continue;
    int follow = 0;
    for (int j = i + 1; j <= std::min(n - 1, i + 3); ++j)
      if (active[j]) ++follow;
    if (follow >= 2) seed = i;
  }
  if (seed < 0) return v;
  const auto [det, layer] = layerSeq[seed].second;

  // Position in the seed layer: x and y each from the most energetic
  // cluster of a view that measures it. In the MTC, a U/V pair gives y
  // through the stereo angle, exactly as MTCSciFiMeasConverter combines
  // them: X = (s_U + s_V)/2, Y = (s_V - s_U)/(2 tan a).
  const edm4hep::Cluster* best[3] = {nullptr, nullptr, nullptr};
  double bestE[3] = {-1.0, -1.0, -1.0};
  double zSum = 0.0, zW = 0.0;
  for (const auto& c : clus) {
    if (c.det != det || c.layer != layer) continue;
    const double e = c.cluster.getEnergy();
    if (c.view >= 0 && c.view < 3 && e > bestE[c.view]) {
      bestE[c.view] = e;
      best[c.view] = &c.cluster;
    }
    zSum += c.z; zW += 1.0;
  }
  v.z = zW > 0.0 ? zSum / zW : layerSeq[seed].first;
  if (det == 0) {
    if (best[0]) v.x = best[0]->getPosition().x;
    if (best[1]) v.y = best[1]->getPosition().y;
  } else if (det == 1) {
    if (best[2]) { v.x = best[2]->getPosition().x; v.y = best[2]->getPosition().y; }
  } else {
    if (best[0] && best[1]) {
      const double sU = best[0]->getPosition().x;
      const double sV = best[1]->getPosition().x;
      v.x = 0.5 * (sU + sV);
      v.y = (tanStereo != 0.0) ? (sV - sU) / (2.0 * tanStereo) : 0.0;
    } else if (best[0] || best[1]) {
      v.x = (best[0] ? best[0] : best[1])->getPosition().x;
    }
    // The scintillator measures y directly, if coarsely (50 mm cells);
    // prefer it to a stereo y from a single unpaired view.
    if (best[2] && !(best[0] && best[1])) {
      v.y = best[2]->getPosition().y;
      if (!best[0] && !best[1]) v.x = best[2]->getPosition().x;
    }
  }
  v.ok = true;
  return v;
}

}  // namespace snd
