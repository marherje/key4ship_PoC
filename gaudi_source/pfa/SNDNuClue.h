#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

// ---------------------------------------------------------------------------
// NuCLUE: CLUE3D in shower units, for a neutrino target made of several
// calorimeters.
//
// The density-based core is CLUE's (Rovere et al., Front. Big Data 3 (2020)
// 591315), as in SNDClue3D.h: every point gets an energy density rho and the
// distance delta to its nearest point of higher density; dense points far
// from any denser one SEED clusters, the rest FOLLOW their nearest-higher.
// What changes is the space the distances are measured in:
//
//   * one 3D metric in the natural units of an electromagnetic shower --
//     transverse offsets in the effective Moliere radius of the stack the
//     points sit in, depth in radiation lengths:
//
//         d^2 = (dx^2 + dy^2) / R_M,eff^2  +  (dt / T)^2,   t in X0,
//
//     with R_M,eff the mean of the two points' detectors. SNDClue3D measures
//     only the transverse distance, inside a fixed window of layers; but an
//     SND layer is about 1 X0 in the SiTarget and several in the MTC, so a
//     window of layers is a different depth in each detector, and within it a
//     point three layers away is as close as one next door. Here the depth
//     is a distance like the others: a point links to the shower core it
//     continues, not to the transversely nearest core within reach. Every
//     scale is a property of the materials (DD4hep), so the same parameters
//     hold on every MOBO geometry;
//
//   * the SAMPLING GAP (depthGap > 0). A sampling calorimeter does not see
//     between its planes: two points in consecutive layers are as close in
//     depth as the detector can tell, however many X0 of absorber lie
//     between them. So the depth term counts only what exceeds depthGap
//     sampling steps, the step being the larger of the two points' X0 to
//     the layer before:
//
//         dt = max(0, |t_a - t_b| - depthGap * max(s_a, s_b)).
//
//     Without it a coarse stack (an MTC station is several X0) breaks a
//     shower layer by layer; with it a fine one (the SiTarget, ~1 X0) still
//     tells a shower three layers on from one next door;
//
//   * DEPTH RESOLUTION (depthStepScale > 0). Depth cannot be resolved more
//     finely than one sampling step, so the depth unit is the larger of T
//     and depthStepScale steps: T_eff = max(T, depthStepScale * max(s_a,
//     s_b)). Where a layer is about T thick (the baseline SiTarget) nothing
//     changes; where it is thicker (a MOBO variant with more tungsten) the
//     depth tolerance grows with it, so an empty layer can be bridged there
//     as here;
//
//   * a single critical distance dc and follower distance dm, dimensionless,
//     for every detector.
//
//   * WEAK POINTS (weakFollow). A layer point built from one view alone has
//     its other coordinate filled in (from the layer or the event), and a
//     cell wider than the Moliere radius (an MTC scintillator tile) does not
//     place a shower core. In a density algorithm such a point is a bridge:
//     sitting between two showers it gathers density from both and becomes
//     the nearest-higher of each. Weak points neither seed, nor lead (they
//     are no one's nearest-higher), nor add to others' density; they follow
//     the nearest denser real point within dm, or join the nearest cluster
//     within the halo reach (max(haloDistance, dm)). The weak points still
//     left over -- a region read only by single views or coarse cells --
//     are then clustered AMONG THEMSELVES with the plain rules, so their
//     energy is never dropped: they lead only where nothing real is. With
//     weakSeed a weak
//     point still seeds when no real point lies within dc of it: an isolated
//     shower read by a coarse or single-view layer keeps its cluster, but a
//     weak point beside a real core never leads. Which point is weak is a
//     property of the readout (DD4hep cell sizes), not of the layout.
//
// Two optional passes after it, each for a failure the plain CLUE has in a
// neutrino event:
//
//   * VERTEX-POINTING MERGE (mergeAngle > 0). Every particle of the event
//     comes from one vertex. A fragment of a shower -- a late photon of an
//     electromagnetic shower, a secondary of a hadronic one -- lies on the
//     line from the vertex through its parent; a cluster of another particle
//     lies off it. A cluster joins a more energetic one when the angle at the
//     vertex between their barycentres is below mergeAngle AND its barycentre
//     is within mergeRay R_M,eff of the ray from the vertex through the
//     other's barycentre.
//
//   * HALO (haloDistance > 0). Points CLUE leaves as outliers -- the low
//     density halo of a shower -- join the cluster of their nearest clustered
//     point if it is within haloDistance (same metric).
//
// O(N^2): an SND event holds a few hundred points.
// ---------------------------------------------------------------------------

namespace snd::nuclue {

struct Point {
  double x = 0.0, y = 0.0, z = 0.0;   // [mm]
  double t = 0.0;                     // depth from the front of the SND [X0]
  double step = 0.0;                  // X0 to the layer before [X0]
  int    layer = 0;
  int    det = 0;                     // 0 = SiTarget, 1 = SiPad, 2 = MTC
  double energy = 0.0;                // [GeV]
  bool   weak = false;                // follows only (see above)
  bool   mipLike = false;             // a minimum-ionising deposit (trail rule)
};

struct Params {
  std::array<double, 3> rm{1.0, 1.0, 1.0};      // R_M,eff per detector [mm]
  double depthScale = 1.0;                      // T [X0]
  double depthGap = 0.0;                        // sampling steps not counted
  double depthStepScale = 0.0;                  // T >= this x the local step
  double dc = 1.0;                              // critical distance
  double dm = 1.0;                              // follower distance
  std::array<double, 3> rhoc{0.02, 0.04, 0.2};  // seed density [GeV]
  double neighbourWeight = 0.5;                 // weight of the others in rho
  double mergeAngle = 0.0;                      // [rad]; 0 = no merge
  double mergeRay = 4.0;                        // [R_M,eff]
  double haloDistance = 0.0;                    // 0 = no halo pass
  double axisRadius = 0.0;                      // [R_M,eff] at the fragment; 0 = off
  double axisCone = 0.0;                        // [rad] growth of that radius downstream
  double axisMinDepth = 3.0;                    // [X0] a fragment starts this far after
  bool   axisVertexVeto = false;                // no merge of a fragment from the vertex
  double axisVetoRadius = 2.0;                  // [R_M,eff] "points at the vertex"
  bool   weakFollow = false;                    // weak points only follow
  bool   trailRule = false;                     // MIP-like points never link upstream
  bool   weakSeed = false;                      // ... unless isolated
};

struct Result {
  std::vector<double> rho, delta;
  std::vector<int> cluster;     // -1: outlier
  std::vector<bool> isSeed;
  int nClusters = 0;
  int nMerged = 0, nHalo = 0, nWeakClusters = 0, nAxisMerged = 0, nAxisVetoed = 0;
};

inline double distance(const Point& a, const Point& b, const Params& p) {
  const double r = 0.5 * (p.rm[a.det] + p.rm[b.det]);
  const double dx = (a.x - b.x) / r, dy = (a.y - b.y) / r;
  const double step = std::max(a.step, b.step);
  const double gap = p.depthGap * step;
  const double T = std::max(p.depthScale, p.depthStepScale * step);
  const double dt = std::max(0.0, std::abs(a.t - b.t) - gap) / T;
  return std::sqrt(dx * dx + dy * dy + dt * dt);
}

// vtxOk false: the merge pass is skipped (no vertex to point to).
inline Result run(const std::vector<Point>& pts, const Params& par,
                  bool vtxOk = false, double vx = 0.0, double vy = 0.0,
                  double vz = 0.0) {
  const int n = static_cast<int>(pts.size());
  Result r;
  r.rho.assign(n, 0.0);
  r.delta.assign(n, std::numeric_limits<double>::infinity());
  r.cluster.assign(n, -1);
  r.isSeed.assign(n, false);
  std::vector<int> nh(n, -1);

  // Points sorted by depth: both searches only look within dc / dm of depth.
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](int a, int b) { return pts[a].t < pts[b].t; });
  std::vector<double> ts(n);
  double maxStep = 0.0;
  for (int k = 0; k < n; ++k) {
    ts[k] = pts[order[k]].t;
    maxStep = std::max(maxStep, pts[k].step);
  }
  const double gapReach = par.depthGap * maxStep;
  const double Tmax = std::max(par.depthScale, par.depthStepScale * maxStep);
  auto window = [&](int i, double reach) {
    const double lo = pts[i].t - reach * Tmax - gapReach;
    const double hi = pts[i].t + reach * Tmax + gapReach;
    return std::make_pair(
        std::lower_bound(ts.begin(), ts.end(), lo) - ts.begin(),
        std::upper_bound(ts.begin(), ts.end(), hi) - ts.begin());
  };

  // 1. density
  for (int i = 0; i < n; ++i) {
    const auto [a, b] = window(i, par.dc);
    for (auto k = a; k < b; ++k) {
      const int j = order[k];
      if (j == i) { r.rho[i] += pts[j].energy; continue; }
      if (pts[j].weak) continue;
      if (distance(pts[i], pts[j], par) < par.dc)
        r.rho[i] += par.neighbourWeight * pts[j].energy;
    }
  }

  // 2. nearest-higher within dm; ties in density ordered by index (no cycles)
  auto higher = [&](int j, int i) {
    return r.rho[j] > r.rho[i] || (r.rho[j] == r.rho[i] && j < i);
  };
  for (int i = 0; i < n; ++i) {
    const auto [a, b] = window(i, par.dm);
    for (auto k = a; k < b; ++k) {
      const int j = order[k];
      if (j == i || pts[j].weak || !higher(j, i)) continue;
      // TRAIL RULE: a charged particle leaving a dense shower is a chain of
      // MIP-like points whose density rises towards the shower it leaves; if
      // each could follow the next one upstream, the whole trail would be
      // zipped into that shower. A MIP-like point only follows a denser point
      // at its own depth or downstream: a trail joins the shower it ends in.
      if (par.trailRule && pts[i].mipLike && pts[j].t < pts[i].t - 1e-9) continue;
      const double d = distance(pts[i], pts[j], par);
      if (d < par.dm && d < r.delta[i]) { r.delta[i] = d; nh[i] = j; }
    }
  }

  // 3. seeds, outliers, followers; 4. labels down the follower chains
  std::vector<std::vector<int>> followers(n);
  std::vector<int> stack;
  for (int i = 0; i < n; ++i) {
    const double rhoc = par.rhoc[pts[i].det];
    bool lead = !pts[i].weak;
    if (!lead && par.weakSeed && r.delta[i] > par.dc) {
      lead = true;                       // isolated from every real point?
      const auto [a, b] = window(i, par.dc);
      for (auto k = a; k < b && lead; ++k) {
        const int j = order[k];
        if (j != i && !pts[j].weak && distance(pts[i], pts[j], par) < par.dc)
          lead = false;
      }
    }
    if (lead && r.rho[i] >= rhoc && r.delta[i] > par.dc) {
      r.isSeed[i] = true;
      r.cluster[i] = r.nClusters++;
      stack.push_back(i);
    } else if (nh[i] >= 0) {
      followers[nh[i]].push_back(i);
    }
  }
  while (!stack.empty()) {
    const int i = stack.back();
    stack.pop_back();
    for (int f : followers[i]) {
      r.cluster[f] = r.cluster[i];
      stack.push_back(f);
    }
  }

  // 5. halo: outliers to the cluster of their nearest clustered point
  if (par.haloDistance > 0.0 || par.weakFollow) {
    std::vector<int> add(n, -1);
    for (int i = 0; i < n; ++i) {
      if (r.cluster[i] >= 0) continue;
      const double reach = pts[i].weak ? std::max(par.haloDistance, par.dm)
                                       : par.haloDistance;
      if (reach <= 0.0) continue;
      double best = reach;
      const auto [a, b] = window(i, reach);
      for (auto k = a; k < b; ++k) {
        const int j = order[k];
        if (r.cluster[j] < 0) continue;
        if (par.trailRule && pts[i].mipLike && pts[j].t < pts[i].t - 1e-9) continue;
        const double d = distance(pts[i], pts[j], par);
        if (d < best) { best = d; add[i] = r.cluster[j]; }
      }
    }
    for (int i = 0; i < n; ++i)
      if (add[i] >= 0) { r.cluster[i] = add[i]; ++r.nHalo; }
  }

  // 5b. weak points still left over: clustered among themselves
  if (par.weakFollow) {
    std::vector<int> rest;
    for (int i = 0; i < n; ++i)
      if (r.cluster[i] < 0 && pts[i].weak) rest.push_back(i);
    if (!rest.empty()) {
      std::vector<Point> sub;
      for (int i : rest) { sub.push_back(pts[i]); sub.back().weak = false; }
      Params sp = par;
      sp.weakFollow = false; sp.mergeAngle = 0.0;
      const Result rr = run(sub, sp);
      for (std::size_t k = 0; k < rest.size(); ++k) {
        if (rr.cluster[k] < 0) continue;
        r.cluster[rest[k]] = r.nClusters + rr.cluster[k];
        r.isSeed[rest[k]] = rr.isSeed[k];
        r.rho[rest[k]] = rr.rho[k];
      }
      r.nClusters += rr.nClusters;
      r.nWeakClusters = rr.nClusters;
    }
  }

  // 5c. axis merge: a fragment that starts downstream of a larger cluster and
  // lies inside the cone around that cluster's own axis is a piece of the same
  // shower -- the late core of an EM shower the depth metric cut, a secondary
  // of a hadronic one. Clusters that start together (particles leaving one
  // vertex) are never merged: the fragment must start axisMinDepth X0 later.
  if (par.axisRadius > 0.0 && r.nClusters > 1) {
    const int m = r.nClusters;
    std::vector<double> e(m, 0.0), sz(m, 0.0), sx(m, 0.0), sy(m, 0.0);
    std::vector<double> szz(m, 0.0), szx(m, 0.0), szy(m, 0.0);
    std::vector<double> t0(m, std::numeric_limits<double>::infinity()), z0(m, 0.0);
    std::vector<double> zmin(m, std::numeric_limits<double>::infinity()), zmax(m, -std::numeric_limits<double>::infinity());
    std::vector<std::array<double, 3>> edet(m, {0.0, 0.0, 0.0});
    for (int i = 0; i < n; ++i) {
      const int c = r.cluster[i];
      if (c < 0) continue;
      const double w = pts[i].energy;
      e[c] += w; sx[c] += w * pts[i].x; sy[c] += w * pts[i].y; sz[c] += w * pts[i].z;
      szz[c] += w * pts[i].z * pts[i].z; szx[c] += w * pts[i].z * pts[i].x;
      szy[c] += w * pts[i].z * pts[i].y;
      if (pts[i].t < t0[c]) { t0[c] = pts[i].t; z0[c] = pts[i].z; }
      zmin[c] = std::min(zmin[c], pts[i].z); zmax[c] = std::max(zmax[c], pts[i].z);
      edet[c][pts[i].det] += w;
    }
    std::vector<double> cx(m), cy(m), cz(m), tx(m, 0.0), ty(m, 0.0);
    std::vector<bool> fitted(m, false);
    std::vector<int> det(m, 0);
    for (int c = 0; c < m; ++c) {
      if (e[c] <= 0.0) continue;
      cx[c] = sx[c] / e[c]; cy[c] = sy[c] / e[c]; cz[c] = sz[c] / e[c];
      const double vzz = szz[c] / e[c] - cz[c] * cz[c];
      if (zmax[c] - zmin[c] > 1.0 && vzz > 0.0) {      // two depths at least
        tx[c] = (szx[c] / e[c] - cz[c] * cx[c]) / vzz;
        ty[c] = (szy[c] / e[c] - cz[c] * cy[c]) / vzz;
        fitted[c] = true;
      }
      det[c] = static_cast<int>(std::max_element(edet[c].begin(), edet[c].end()) - edet[c].begin());
    }
    std::vector<int> byE(m);
    std::iota(byE.begin(), byE.end(), 0);
    std::sort(byE.begin(), byE.end(), [&](int a, int b) { return e[a] > e[b]; });
    std::vector<int> owner(m);
    std::iota(owner.begin(), owner.end(), 0);
    auto root = [&](int c) { while (owner[c] != c) c = owner[c]; return c; };
    for (int kb = 1; kb < m; ++kb) {
      const int b = byE[kb];
      if (e[b] <= 0.0) continue;
      int bestA = -1;
      double bestD = std::numeric_limits<double>::infinity();
      for (int ka = 0; ka < kb; ++ka) {
        const int a = byE[ka];
        if (root(a) != a || e[a] <= 0.0) continue;           // only into a survivor
        if (t0[b] < t0[a] + par.axisMinDepth) continue;       // must start downstream
        const double dzb = cz[b] - cz[a];
        const double ax = cx[a] + tx[a] * dzb, ay = cy[a] + ty[a] * dzb;
        const double d = std::hypot(cx[b] - ax, cy[b] - ay) * std::cos(std::atan(std::hypot(tx[a], ty[a])));
        const double reach = par.axisRadius * par.rm[det[b]] +
                             std::tan(par.axisCone) * std::max(0.0, cz[b] - z0[a]);
        if (d >= reach || d >= bestD) continue;
        // An independent particle from the vertex, not a secondary of a: its
        // own axis, followed upstream, passes through the event vertex (within
        // axisVetoRadius R_M,eff) and closer to it than to a's start. Hadrons
        // leave the vertex as MIP-like tracks and shower tens of X0 later, so
        // "starts downstream" alone does not tell them from secondaries.
        if (par.axisVertexVeto && vtxOk && fitted[b]) {
          const double xv = cx[b] + tx[b] * (vz - cz[b]), yv = cy[b] + ty[b] * (vz - cz[b]);
          const double dV = std::hypot(xv - vx, yv - vy);
          const double xa = cx[a] + tx[a] * (z0[a] - cz[a]), ya = cy[a] + ty[a] * (z0[a] - cz[a]);
          const double xb = cx[b] + tx[b] * (z0[a] - cz[b]), yb = cy[b] + ty[b] * (z0[a] - cz[b]);
          const double dA = std::hypot(xb - xa, yb - ya);
          if (dV < par.axisVetoRadius * par.rm[det[b]] && dV < dA) { ++r.nAxisVetoed; continue; }
        }
        bestD = d; bestA = a;
      }
      if (bestA >= 0) { owner[b] = bestA; ++r.nAxisMerged; }
    }
    std::vector<int> relabel(m, -1);
    int k = 0;
    for (int c = 0; c < m; ++c)
      if (root(c) == c) relabel[c] = k++;
    for (int i = 0; i < n; ++i)
      if (r.cluster[i] >= 0) r.cluster[i] = relabel[root(r.cluster[i])];
    r.nClusters = k;
  }

  // 6. vertex-pointing merge, smallest clusters first into larger ones
  if (par.mergeAngle > 0.0 && vtxOk && r.nClusters > 1) {
    const int m = r.nClusters;
    std::vector<double> e(m, 0.0), bx(m, 0.0), by(m, 0.0), bz(m, 0.0);
    std::vector<int> det(m, 0);
    std::vector<double> edet(3 * m, 0.0);
    for (int i = 0; i < n; ++i) {
      const int c = r.cluster[i];
      if (c < 0) continue;
      const double w = pts[i].energy;
      e[c] += w; bx[c] += w * pts[i].x; by[c] += w * pts[i].y; bz[c] += w * pts[i].z;
      edet[3 * c + pts[i].det] += w;
    }
    for (int c = 0; c < m; ++c) {
      if (e[c] <= 0.0) continue;
      bx[c] /= e[c]; by[c] /= e[c]; bz[c] /= e[c];
      det[c] = static_cast<int>(
          std::max_element(edet.begin() + 3 * c, edet.begin() + 3 * c + 3) -
          (edet.begin() + 3 * c));
    }
    std::vector<int> byE(m);
    std::iota(byE.begin(), byE.end(), 0);
    std::sort(byE.begin(), byE.end(), [&](int a, int b) { return e[a] > e[b]; });
    std::vector<int> owner(m);
    std::iota(owner.begin(), owner.end(), 0);
    auto root = [&](int c) { while (owner[c] != c) c = owner[c]; return c; };
    for (int kb = 1; kb < m; ++kb) {
      const int b = byE[kb];
      if (e[b] <= 0.0) continue;
      const double rbx = bx[b] - vx, rby = by[b] - vy, rbz = bz[b] - vz;
      const double nb = std::sqrt(rbx * rbx + rby * rby + rbz * rbz);
      if (nb <= 0.0) continue;
      int bestA = -1;
      double bestAng = par.mergeAngle;
      for (int ka = 0; ka < kb; ++ka) {
        const int a = byE[ka];
        const double rax = bx[a] - vx, ray = by[a] - vy, raz = bz[a] - vz;
        const double na = std::sqrt(rax * rax + ray * ray + raz * raz);
        if (na <= 0.0) continue;
        const double c =
            std::clamp((rax * rbx + ray * rby + raz * rbz) / (na * nb), -1.0, 1.0);
        const double ang = std::acos(c);
        if (ang >= bestAng) continue;
        // distance of B's barycentre from the ray vertex -> A
        const double along = nb * c;
        const double perp = std::sqrt(std::max(0.0, nb * nb - along * along));
        if (along <= 0.0 || perp > par.mergeRay * par.rm[det[b]]) continue;
        bestAng = ang;
        bestA = a;
      }
      if (bestA >= 0) { owner[b] = root(bestA); ++r.nMerged; }
    }
    std::vector<int> relabel(m, -1);
    int k = 0;
    for (int c = 0; c < m; ++c)
      if (root(c) == c) relabel[c] = k++;
    for (int i = 0; i < n; ++i)
      if (r.cluster[i] >= 0) r.cluster[i] = relabel[root(r.cluster[i])];
    r.nClusters = k;   // a merged cluster keeps the seeds of both
  }
  return r;
}

}  // namespace snd::nuclue
