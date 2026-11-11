#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

// ---------------------------------------------------------------------------
// Longitudinal cone linking on the SND's layer points.
//
// CyberPFA's LongiConeLinking (the plan's phase 4.3 before CLUE3D was chosen),
// kept as the alternative to SNDClue3D.h so the two can be compared on the
// same layer points. It assumes what CLUE3D does not: that every shower
// comes out of the interaction vertex.
//
// The points are walked layer by layer down the beam, the most energetic of a
// layer first. Each shower keeps
//   * an AXIS, the direction from the vertex to its energy barycentre --
//     from the vertex to the seed at first, re-computed after every point
//     it takes;
//   * an ANCHOR, the energy barycentre of the points it took in its most
//     recent layer.
// A point joins the shower it lies closest to, relative to the cone of
// half-angle ConeAngle opened along the axis from the anchor: d = point -
// anchor, L = d . axis, r = |d - L axis|, and it fits if r < max(L tan(angle),
// MinRadius[det]). The floor is a detector's cell scale (the cone has no
// width at its apex, and a SiPad pad or an MTC tile is wider than any cone
// one layer on). A shower can skip at most MaxLayerSkip empty layers.
//
// CyberClusterMod (axisMode 1, 2): the axis is not the vertex direction but
// the shower's OWN energy-weighted line fit x(z), y(z) through the points it
// has taken, refitted after every point, once it spans two depths; until then
// the vertex direction (mode 2) or the beam axis (mode 1). In a neutrino
// event the vertex is inside the calorimeter: every cone shares one apex near
// it, and a reconstructed vertex off by a few cm tilts every axis. The own
// fit makes the cone follow the shower it is building, as in CyberPFA's
// calorimeter where the particles arrive already apart from a far vertex.
//
// A point no shower takes seeds a new one if it holds SeedMIP or more;
// otherwise it is left out, as an outlier. SeedMIP = 0 lets every point
// seed, so the cone keeps all the energy, which CLUE3D's outliers do not.
//
// O(N x showers) per event, a few hundred points.
// ---------------------------------------------------------------------------

namespace snd::cone {

struct Point {
  double x = 0.0, y = 0.0, z = 0.0;  // position [mm]
  int    layer = 0;          // index in the beam-ordered layer sequence
  int    det = 0;            // 0 = SiTarget, 1 = SiPad, 2 = MTC
  double energy = 0.0;       // [GeV]
  double mips = 0.0;         // MIPs of the layer clusters behind the point
};

struct Params {
  double coneAngle = 0.3;                           // half-angle [rad]
  std::array<double, 3> minRadius{10.0, 15.0, 40.0};  // floor [mm]
  int    maxLayerSkip = 2;   // empty layers a shower may jump
  double seedMip = 0.0;      // MIPs an unlinked point needs to seed
  int    axisMode = 0;       // 0 vertex -> barycentre; 1 own fit (beam
                             // before); 2 own fit (vertex direction before)
};

struct Result {
  std::vector<int> cluster;  // -1 for outliers
  std::vector<bool> isSeed;
  int nClusters = 0;
};

inline Result run(const std::vector<Point>& pts, double vx, double vy,
                  double vz, const Params& par) {
  const int n = static_cast<int>(pts.size());
  Result r;
  r.cluster.assign(n, -1);
  r.isSeed.assign(n, false);

  struct Shower {
    double e = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;   // all points
    int    lastLayer = -1;
    double le = 0.0, lx = 0.0, ly = 0.0, lz = 0.0;  // points of lastLayer
    double ax = 0.0, ay = 0.0, az = 1.0;             // unit axis
    double szz = 0.0, szx = 0.0, szy = 0.0;          // own fit (about z = 0)
    double z0 = 0.0;                                 // reference depth
  };
  std::vector<Shower> sh;

  // Axis from the vertex to (x, y, z); straight down the beam if the point
  // sits on the vertex.
  auto axisTo = [&](Shower& s, double x, double y, double z) {
    const double dx = x - vx, dy = y - vy, dz = z - vz;
    const double nrm = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (nrm < 1e-6) { s.ax = 0.0; s.ay = 0.0; s.az = 1.0; return; }
    s.ax = dx / nrm; s.ay = dy / nrm; s.az = dz / nrm;
  };
  auto add = [&](Shower& s, const Point& p) {
    if (p.layer != s.lastLayer) {
      s.lastLayer = p.layer;
      s.le = s.lx = s.ly = s.lz = 0.0;
    }
    const double w = p.energy;
    s.le += w; s.lx += w * p.x; s.ly += w * p.y; s.lz += w * p.z;
    if (s.e == 0.0) s.z0 = p.z;
    const double u = p.z - s.z0;
    s.e += w; s.sx += w * p.x; s.sy += w * p.y; s.sz += w * p.z;
    s.szz += w * u * u; s.szx += w * u * p.x; s.szy += w * u * p.y;
    if (s.e <= 0.0) return;
    const double cx = s.sx / s.e, cy = s.sy / s.e, cu = s.sz / s.e - s.z0;
    const double vzz = s.szz / s.e - cu * cu;
    if (par.axisMode > 0 && vzz > 1.0) {             // two depths at least [mm^2]
      const double tx = (s.szx / s.e - cu * cx) / vzz;
      const double ty = (s.szy / s.e - cu * cy) / vzz;
      const double nrm = std::sqrt(tx * tx + ty * ty + 1.0);
      s.ax = tx / nrm; s.ay = ty / nrm; s.az = 1.0 / nrm;
    } else if (par.axisMode == 1) {
      s.ax = 0.0; s.ay = 0.0; s.az = 1.0;
    } else {
      axisTo(s, cx, cy, s.sz / s.e);
    }
  };

  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    if (pts[a].layer != pts[b].layer) return pts[a].layer < pts[b].layer;
    if (pts[a].energy != pts[b].energy) return pts[a].energy > pts[b].energy;
    return a < b;
  });

  const double tanA = std::tan(par.coneAngle);
  for (int i : order) {
    const Point& p = pts[i];
    int best = -1;
    double bestScore = 1.0;
    for (int k = 0; k < static_cast<int>(sh.size()); ++k) {
      const Shower& s = sh[k];
      const int gap = p.layer - s.lastLayer - 1;
      if (gap > par.maxLayerSkip) continue;
      const double ax = s.le > 0.0 ? s.lx / s.le : 0.0;
      const double ay = s.le > 0.0 ? s.ly / s.le : 0.0;
      const double az = s.le > 0.0 ? s.lz / s.le : 0.0;
      const double dx = p.x - ax, dy = p.y - ay, dz = p.z - az;
      const double L = dx * s.ax + dy * s.ay + dz * s.az;
      const double rx = dx - L * s.ax, ry = dy - L * s.ay, rz = dz - L * s.az;
      const double rT = std::sqrt(rx * rx + ry * ry + rz * rz);
      const double R = std::max(std::max(L, 0.0) * tanA, par.minRadius[p.det]);
      const double score = rT / R;
      if (score < bestScore) { bestScore = score; best = k; }
    }
    if (best >= 0) {
      r.cluster[i] = best;
      add(sh[best], p);
    } else if (p.mips >= par.seedMip) {
      r.cluster[i] = static_cast<int>(sh.size());
      r.isSeed[i] = true;
      sh.emplace_back();
      add(sh.back(), p);
    }
  }
  r.nClusters = static_cast<int>(sh.size());
  return r;
}

// CyberPFA's AxisMergingAlg, after the linking: the cone splits one shower
// into several pieces whenever a layer's points fall outside the cone of the
// piece that started first. From the most energetic cluster down, a smaller
// cluster B is merged into A when their axes agree (angle below MergeAngle),
// B's energy barycentre lies within MergeRadius[det] of A's axis, and their
// layer ranges overlap or come within MaxLayerSkip of each other. Repeated
// until nothing merges. Axes are energy-weighted straight-line fits x(z),
// y(z), along +z for a one-layer cluster.
struct MergeParams {
  double angle = 0.3;                                  // [rad]
  std::array<double, 3> radius{28.0, 14.0, 40.0};      // [mm] per detector
  int    maxLayerSkip = 2;
};

inline void mergeAxes(const std::vector<Point>& pts, Result& r,
                      const MergeParams& mp) {
  struct Axis {
    double e = 0.0, cx = 0.0, cy = 0.0, cz = 0.0, tx = 0.0, ty = 0.0;
    int lo = 1 << 30, hi = -1, det = 0;
    bool alive = false;
  };
  for (int pass = 0; pass < 20; ++pass) {
    std::vector<Axis> ax(r.nClusters);
    for (std::size_t i = 0; i < pts.size(); ++i) {
      const int k = r.cluster[i];
      if (k < 0) continue;
      auto& a = ax[k];
      const double w = pts[i].energy;
      a.e += w; a.cx += w * pts[i].x; a.cy += w * pts[i].y; a.cz += w * pts[i].z;
      a.lo = std::min(a.lo, pts[i].layer);
      a.hi = std::max(a.hi, pts[i].layer);
      a.alive = true;
    }
    for (auto& a : ax)
      if (a.e > 0.0) { a.cx /= a.e; a.cy /= a.e; a.cz /= a.e; }
    std::vector<std::array<double, 3>> m(r.nClusters, {0.0, 0.0, 0.0});
    for (std::size_t i = 0; i < pts.size(); ++i) {
      const int k = r.cluster[i];
      if (k < 0) continue;
      const double w = pts[i].energy, u = pts[i].z - ax[k].cz;
      m[k][0] += w * u * u;
      m[k][1] += w * u * (pts[i].x - ax[k].cx);
      m[k][2] += w * u * (pts[i].y - ax[k].cy);
    }
    for (int k = 0; k < r.nClusters; ++k)
      if (m[k][0] > 0.0) { ax[k].tx = m[k][1] / m[k][0]; ax[k].ty = m[k][2] / m[k][0]; }
    // the detector of a cluster's barycentre: that of its most upstream point
    for (std::size_t i = 0; i < pts.size(); ++i) {
      const int k = r.cluster[i];
      if (k >= 0 && pts[i].layer == ax[k].lo) ax[k].det = pts[i].det;
    }

    std::vector<int> byE(r.nClusters);
    std::iota(byE.begin(), byE.end(), 0);
    std::sort(byE.begin(), byE.end(),
              [&](int a, int b) { return ax[a].e > ax[b].e; });
    std::vector<int> into(r.nClusters, -1);
    bool merged = false;
    for (std::size_t ia = 0; ia < byE.size(); ++ia) {
      const int A = byE[ia];
      if (!ax[A].alive || into[A] >= 0) continue;
      const double na = std::sqrt(ax[A].tx * ax[A].tx + ax[A].ty * ax[A].ty + 1.0);
      for (std::size_t ib = ia + 1; ib < byE.size(); ++ib) {
        const int B = byE[ib];
        if (!ax[B].alive || into[B] >= 0) continue;
        const auto& a = ax[A];
        const auto& b = ax[B];
        if (b.lo > a.hi + mp.maxLayerSkip + 1 || a.lo > b.hi + mp.maxLayerSkip + 1)
          continue;
        const double nb = std::sqrt(b.tx * b.tx + b.ty * b.ty + 1.0);
        const double c = (a.tx * b.tx + a.ty * b.ty + 1.0) / (na * nb);
        if (std::acos(std::clamp(c, -1.0, 1.0)) > mp.angle) continue;
        const double xa = a.cx + a.tx * (b.cz - a.cz);
        const double ya = a.cy + a.ty * (b.cz - a.cz);
        if (std::hypot(b.cx - xa, b.cy - ya) > mp.radius[b.det]) continue;
        into[B] = A;
        merged = true;
      }
    }
    if (!merged) break;
    for (auto& k : r.cluster)
      if (k >= 0 && into[k] >= 0) k = into[k];
    // relabel 0..n-1
    std::vector<int> lab(r.nClusters, -1);
    int nNew = 0;
    for (auto& k : r.cluster) {
      if (k < 0) continue;
      if (lab[k] < 0) lab[k] = nNew++;
      k = lab[k];
    }
    r.nClusters = nNew;
  }
}

}  // namespace snd::cone
