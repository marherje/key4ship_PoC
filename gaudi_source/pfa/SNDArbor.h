#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <vector>

// ---------------------------------------------------------------------------
// Arbor on the SND's layer points (M. Ruan and H. Videau, "Arbor, a new
// approach of the Particle Flow Algorithm", arXiv:1403.4784), the third 3D
// clustering of SNDHadronicClusterer next to CLUE3D (SNDClue3D.h) and the
// cone linking (SNDConeLinking.h), on the same points.
//
// A shower read as a tree: every point is reached from one point upstream of
// it, the branches are the charged particles inside the shower and the root is
// where it starts. Three steps:
//
//   1. LINKS. From each point to the points downstream of it within
//      DepthX0 radiation lengths -- always including the next layer, however
//      thick -- and within Radius[det] transversely (one effective Moliere
//      radius of the downstream point's detector, by default): the candidate
//      parents of the downstream point. Only forward links, so a tree cannot
//      loop. The window is a depth, not a layer count: three layers are 3 X0
//      in the baseline SiTarget and 7 X0 with 8 mm of tungsten, and a window
//      counted in layers lost half the EM completeness there (2026-10-23).
//   2. ONE PARENT PER POINT. The candidate whose link continues the parent's
//      own incoming direction best -- the smallest angle between the link and
//      the direction the parent was reached from (straight down the beam for
//      a root) -- with the transverse distance, in units of the radius, added
//      as a tie-breaker. Points are visited layer by layer, so every parent's
//      direction is known when it is needed. A point with no candidate is a
//      root.
//   3. TREES. Every point belongs to the tree of its root. A tree smaller
//      than MinPoints joins the tree with the nearest point within the same
//      depth window and within 2 radii, if there is one -- the pieces of
//      a shower's halo that no link reached -- and stays on its own otherwise:
//      nothing is thrown away, as in the cone linking with SeedMIP = 0.
//
// Distances are transverse only, in mm, and the radius comes in per detector
// in mm already scaled to the stack's Moliere radius by the caller, so the
// same parameters mean the same in every geometry variant.
// ---------------------------------------------------------------------------

namespace snd::arbor {

struct Point {
  double x = 0.0, y = 0.0, z = 0.0;  // position [mm]
  int    layer = 0;                  // index in the beam-ordered sequence
  int    det = 0;                    // 0 = SiTarget, 1 = SiPad, 2 = MTC
  double energy = 0.0;               // [GeV]
  double depthX0 = 0.0;              // depth of its layer [X0]
};

struct Params {
  double depthX0 = 3.0;                            // forward link window [X0]
  std::array<double, 3> radius{28.0, 14.0, 22.0};  // [mm] per detector
  int    minPoints = 3;                            // smaller trees are merged
};

struct Result {
  std::vector<int> cluster;   // tree label per point
  std::vector<int> parent;    // -1 for a root
  std::vector<bool> isRoot;
  int nClusters = 0;
};

// Whether q (downstream) may link to p: a later layer, the next one or one
// within the depth window.
inline bool inWindow(const Point& p, const Point& q, const Params& par) {
  const int gap = q.layer - p.layer;
  return gap == 1 || (gap > 1 && q.depthX0 - p.depthX0 <= par.depthX0);
}

inline Result run(const std::vector<Point>& pts, const Params& par) {
  const int n = static_cast<int>(pts.size());
  Result r;
  r.cluster.assign(n, -1);
  r.parent.assign(n, -1);
  r.isRoot.assign(n, false);
  if (n == 0) return r;

  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return pts[a].layer != pts[b].layer ? pts[a].layer < pts[b].layer : a < b;
  });

  // incoming unit direction of every point
  std::vector<std::array<double, 3>> dir(n, {0.0, 0.0, 1.0});

  // points by layer, so a point only looks at the layers of its window (on
  // hits there are thousands of points per event)
  std::map<int, std::vector<int>> byLayer;
  for (int i = 0; i < n; ++i) byLayer[pts[i].layer].push_back(i);
  auto upstream = [&](const Point& q, auto&& visit) {
    auto it = byLayer.lower_bound(q.layer);
    while (it != byLayer.begin()) {
      --it;
      const Point& p0 = pts[it->second.front()];
      if (!inWindow(p0, q, par)) break;
      for (int i : it->second) visit(i);
    }
  };

  for (int j : order) {
    const Point& q = pts[j];
    const double R = par.radius[q.det];
    int best = -1;
    double bestScore = std::numeric_limits<double>::infinity();
    upstream(q, [&](int i) {
      const Point& p = pts[i];
      const double dx = q.x - p.x, dy = q.y - p.y, dz = q.z - p.z;
      const double rT = std::hypot(dx, dy);
      if (rT > R || dz <= 0.0) return;
      const double nrm = std::sqrt(dx * dx + dy * dy + dz * dz);
      const auto& d = dir[i];
      const double c = (dx * d[0] + dy * d[1] + dz * d[2]) / nrm;
      const double score = std::acos(std::clamp(c, -1.0, 1.0)) + 1e-3 * rT / R;
      if (score < bestScore) { bestScore = score; best = i; }
    });
    if (best >= 0) {
      r.parent[j] = best;
      const Point& p = pts[best];
      const double dx = q.x - p.x, dy = q.y - p.y, dz = q.z - p.z;
      const double nrm = std::sqrt(dx * dx + dy * dy + dz * dz);
      dir[j] = {dx / nrm, dy / nrm, dz / nrm};
    } else {
      r.isRoot[j] = true;
    }
  }

  // roots name the trees; parents are always visited before their children
  std::vector<int> root(n, -1);
  for (int j : order) root[j] = r.parent[j] < 0 ? j : root[r.parent[j]];
  std::vector<int> size(n, 0);
  for (int j = 0; j < n; ++j) ++size[root[j]];

  // small trees join the nearest big one, if one is close enough
  std::vector<int> target(n, -1);
  for (int t = 0; t < n; ++t) {
    if (root[t] != t || size[t] >= par.minPoints) continue;
    double bestD = std::numeric_limits<double>::infinity();
    int bestRoot = -1;
    for (int j = 0; j < n; ++j) {
      if (root[j] != t) continue;
      for (const auto& [l, idx] : byLayer) {
        if (std::abs(l - pts[j].layer) > 8) continue;
        for (int k : idx) {
        if (size[root[k]] < par.minPoints) continue;
        if (!inWindow(pts[k], pts[j], par) && !inWindow(pts[j], pts[k], par) &&
            pts[k].layer != pts[j].layer)
          continue;
        const double d = std::hypot(pts[k].x - pts[j].x, pts[k].y - pts[j].y);
        if (d < 2.0 * par.radius[pts[j].det] && d < bestD) {
          bestD = d;
          bestRoot = root[k];
        }
        }
      }
    }
    target[t] = bestRoot;
  }

  std::vector<int> label(n, -1);
  for (int j = 0; j < n; ++j) {
    int t = root[j];
    if (target[t] >= 0) t = target[t];
    if (label[t] < 0) label[t] = r.nClusters++;
    r.cluster[j] = label[t];
  }
  return r;
}

}  // namespace snd::arbor
