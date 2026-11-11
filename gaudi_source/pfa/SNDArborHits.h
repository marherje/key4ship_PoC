#pragma once

#include "SNDArbor.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <vector>

// ---------------------------------------------------------------------------
// Arbor on hits, the way it was designed (Ruan and Videau), instead of on the
// paired layer points the other 3D algorithms share.
//
// The SND does not give 3D hits everywhere: the SiTarget reads x and y on
// separate strip planes and the MTC SciFi two stereo coordinates. So the trees
// are grown per VIEW and the views are put together afterwards:
//
//   1. TREES PER VIEW (snd::arbor::run). SiTarget X strips in (x, z), Y strips
//      in (y, z), MTC U and V in (s, z) -- one transverse coordinate each --
//      and the SiPad pads and MTC tiles in (x, y, z). Same depth window and
//      Moliere-scaled radius as Arbor on points.
//   2. VIEWS INTO OBJECTS. In the SiTarget an X tree pairs with the Y tree
//      that best shares its layers and its energy (Jaccard overlap of the
//      layer sets x energy ratio, greedy from the most energetic, above
//      PairMinScore); U with V the same way in the MTC, and an MTC tile tree
//      joins the U/V object whose layers it overlaps most. SiPad trees are
//      objects already; an unpaired view tree is an object of its own.
//   3. ACROSS DETECTORS. An object starting in the SiPad or the MTC continues
//      an object of an upstream detector that ends within the depth window
//      before it and whose trunk, extrapolated, passes within ChainRadius
//      effective Moliere radii of its start.
//
// The result is a label per layer cluster (the object holding most of its
// hits' energy), so the 3D clusters keep the format of the other algorithms,
// and per object its ROOT -- the most upstream root of its trees, i.e. where
// the shower starts -- and its TRUNK, the direction of its first
// TrunkDepthX0, which ClusterOnset can use as the start and the initial
// direction.
// ---------------------------------------------------------------------------

namespace snd::arborhits {

struct Hit {
  int    det = 0, view = 0, layer = 0;   // layer: index in the beam sequence
  double depthX0 = 0.0;
  double x = 0.0, y = 0.0, z = 0.0;      // as stored (1D views: see measured())
  double energy = 0.0;
  int    lc = -1;                        // index of its layer cluster
};

struct Params {
  arbor::Params arbor;                   // depth window, radius per det, min points
  std::array<double, 3> rm{28.0, 14.0, 22.0};   // effective Moliere radii [mm]
  double tanStereo = 0.0875;
  double pairMinScore = 0.1;
  double chainRadiusRm = 2.0;
  double trunkDepthX0 = 3.0;
};

struct Root {
  double z = std::numeric_limits<double>::quiet_NaN();
  double x = std::numeric_limits<double>::quiet_NaN();
  double y = std::numeric_limits<double>::quiet_NaN();
  double tx = std::numeric_limits<double>::quiet_NaN();
  double ty = std::numeric_limits<double>::quiet_NaN();
};

struct Result {
  std::vector<int> lcLabel;   // per layer cluster, -1 if it had no hit
  std::vector<Root> roots;    // per label
  int nClusters = 0;
};

// The coordinate(s) a hit measures: (u, v, is2D). For 1D views u is the
// measured coordinate (x, y or the stereo s) and v is unused.
inline void measured(const Hit& h, double* u, double* v, bool* twoD) {
  *twoD = h.view == 2;
  if (h.view == 2) { *u = h.x; *v = h.y; return; }
  *v = 0.0;
  *u = (h.det == 0 && h.view == 1) ? h.y : h.x;
}

inline Result run(const std::vector<Hit>& hits, int nLayerClusters,
                  const Params& par) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Result out;
  out.lcLabel.assign(nLayerClusters, -1);

  // --- 1. trees per view ---------------------------------------------------
  struct Tree {
    int det = 0, view = 0;
    double e = 0.0;
    std::vector<int> layers;           // sorted unique
    int first = 1 << 30, last = -1;
    double firstDepth = 0.0, lastDepth = 0.0;
    double rootZ = 0.0, rootU = 0.0, rootV = 0.0;
    double tu = 0.0, tv = 0.0;         // trunk slopes du/dz, dv/dz
    double endU = 0.0, endV = 0.0, endZ = 0.0;
    bool twoD = false;
  };
  std::vector<Tree> trees;
  std::vector<int> treeOfHit(hits.size(), -1);

  std::map<std::pair<int, int>, std::vector<int>> groups;
  for (std::size_t i = 0; i < hits.size(); ++i)
    groups[{hits[i].det, hits[i].view}].push_back(static_cast<int>(i));

  for (const auto& [key, idx] : groups) {
    std::vector<arbor::Point> pts;
    pts.reserve(idx.size());
    for (int i : idx) {
      double u, v; bool twoD;
      measured(hits[i], &u, &v, &twoD);
      pts.push_back({u, v, hits[i].z, hits[i].layer, hits[i].det,
                     hits[i].energy, hits[i].depthX0});
    }
    const auto res = arbor::run(pts, par.arbor);
    const int base = static_cast<int>(trees.size());
    trees.resize(base + res.nClusters);
    for (int k = 0; k < res.nClusters; ++k) {
      trees[base + k].det = key.first;
      trees[base + k].view = key.second;
      trees[base + k].twoD = key.second == 2;
    }
    // per tree: energy, layers, root (most upstream point), end barycentre
    std::vector<std::vector<int>> members(res.nClusters);
    for (std::size_t j = 0; j < idx.size(); ++j)
      if (res.cluster[j] >= 0) members[res.cluster[j]].push_back(static_cast<int>(j));
    for (int k = 0; k < res.nClusters; ++k) {
      Tree& t = trees[base + k];
      double rootDepth = std::numeric_limits<double>::infinity();
      for (int j : members[k]) {
        const auto& p = pts[j];
        treeOfHit[idx[j]] = base + k;
        t.e += p.energy;
        t.layers.push_back(p.layer);
        if (p.layer < t.first) { t.first = p.layer; t.firstDepth = p.depthX0; }
        if (p.layer > t.last) { t.last = p.layer; t.lastDepth = p.depthX0; }
        if (p.depthX0 < rootDepth ||
            (p.depthX0 == rootDepth && p.energy > 0.0)) {
          rootDepth = p.depthX0;
          t.rootZ = p.z; t.rootU = p.x; t.rootV = p.y;
        }
      }
      std::sort(t.layers.begin(), t.layers.end());
      t.layers.erase(std::unique(t.layers.begin(), t.layers.end()), t.layers.end());
      // trunk: energy-weighted straight line through the points of the
      // first TrunkDepthX0; end: barycentre of the last two layers
      double sw = 0, sz = 0, su = 0, sv = 0, szz = 0, szu = 0, szv = 0;
      double ew = 0, ez = 0, eu = 0, ev = 0;
      for (int j : members[k]) {
        const auto& p = pts[j];
        if (p.depthX0 - t.firstDepth <= par.trunkDepthX0) {
          const double w = p.energy;
          sw += w; sz += w * p.z; su += w * p.x; sv += w * p.y;
          szz += w * p.z * p.z; szu += w * p.z * p.x; szv += w * p.z * p.y;
        }
        if (p.layer >= t.last - 1) {
          ew += p.energy; ez += p.energy * p.z;
          eu += p.energy * p.x; ev += p.energy * p.y;
        }
      }
      const double den = sw * szz - sz * sz;
      if (sw > 0 && std::abs(den) > 1e-9) {
        t.tu = (sw * szu - sz * su) / den;
        t.tv = (sw * szv - sz * sv) / den;
      }
      if (ew > 0) { t.endZ = ez / ew; t.endU = eu / ew; t.endV = ev / ew; }
    }
  }

  // --- 2. views into objects -------------------------------------------------
  struct Obj {
    std::vector<int> trees;
    int det = 0, first = 1 << 30, last = -1;
    double firstDepth = 0.0, lastDepth = 0.0, e = 0.0;
    // position and slopes in (x, y), NaN where no view measures them
    double rootZ = 0.0, rx = std::numeric_limits<double>::quiet_NaN(),
           ry = std::numeric_limits<double>::quiet_NaN(),
           tx = std::numeric_limits<double>::quiet_NaN(),
           ty = std::numeric_limits<double>::quiet_NaN();
    double endZ = 0.0, ex = std::numeric_limits<double>::quiet_NaN(),
           ey = std::numeric_limits<double>::quiet_NaN();
  };
  std::vector<Obj> objs;
  std::vector<int> objOfTree(trees.size(), -1);

  auto overlap = [&](const Tree& a, const Tree& b) {
    std::vector<int> inter;
    std::set_intersection(a.layers.begin(), a.layers.end(), b.layers.begin(),
                          b.layers.end(), std::back_inserter(inter));
    const double uni = a.layers.size() + b.layers.size() - inter.size();
    return uni > 0 ? inter.size() / uni : 0.0;
  };
  auto pairViews = [&](int det, int v0, int v1) {
    std::vector<int> A, B;
    for (std::size_t t = 0; t < trees.size(); ++t) {
      if (trees[t].det != det) continue;
      if (trees[t].view == v0) A.push_back(static_cast<int>(t));
      else if (trees[t].view == v1) B.push_back(static_cast<int>(t));
    }
    std::sort(A.begin(), A.end(), [&](int a, int b) { return trees[a].e > trees[b].e; });
    std::vector<bool> used(trees.size(), false);
    for (int a : A) {
      int best = -1;
      double bestS = par.pairMinScore;
      for (int b : B) {
        if (used[b]) continue;
        const double ea = trees[a].e, eb = trees[b].e;
        const double s = overlap(trees[a], trees[b]) *
                         (std::max(ea, eb) > 0 ? std::min(ea, eb) / std::max(ea, eb) : 0.0);
        if (s > bestS) { bestS = s; best = b; }
      }
      Obj o;
      o.trees.push_back(a);
      if (best >= 0) { o.trees.push_back(best); used[best] = true; }
      objs.push_back(o);
    }
    for (int b : B)
      if (!used[b]) { Obj o; o.trees.push_back(b); objs.push_back(o); }
  };
  pairViews(0, 0, 1);   // SiTarget X with Y
  pairViews(2, 0, 1);   // MTC U with V
  for (std::size_t t = 0; t < trees.size(); ++t) {
    if (trees[t].det == 1) { Obj o; o.trees.push_back(static_cast<int>(t)); objs.push_back(o); }
  }
  // MTC tiles join the U/V object they overlap most
  for (std::size_t t = 0; t < trees.size(); ++t) {
    if (!(trees[t].det == 2 && trees[t].view == 2)) continue;
    int best = -1;
    double bestS = par.pairMinScore;
    for (std::size_t o = 0; o < objs.size(); ++o) {
      const Tree& f = trees[objs[o].trees.front()];
      if (f.det != 2 || f.view == 2) continue;
      const double s = overlap(trees[t], f);
      if (s > bestS) { bestS = s; best = static_cast<int>(o); }
    }
    if (best >= 0) objs[best].trees.push_back(static_cast<int>(t));
    else { Obj o; o.trees.push_back(static_cast<int>(t)); objs.push_back(o); }
  }

  // object geometry from its trees
  for (std::size_t o = 0; o < objs.size(); ++o) {
    Obj& ob = objs[o];
    double uU = nan, uV = nan, tU = nan, tV = nan, eU = nan, eV = nan;
    for (int t : ob.trees) {
      const Tree& tr = trees[t];
      objOfTree[t] = static_cast<int>(o);
      ob.det = tr.det;
      ob.e += tr.e;
      if (tr.first < ob.first) { ob.first = tr.first; ob.firstDepth = tr.firstDepth; ob.rootZ = tr.rootZ; }
      if (tr.last > ob.last) { ob.last = tr.last; ob.lastDepth = tr.lastDepth; ob.endZ = tr.endZ; }
      if (tr.twoD) {
        if (std::isnan(ob.rx)) { ob.rx = tr.rootU; ob.ry = tr.rootV; ob.tx = tr.tu; ob.ty = tr.tv;
                                 ob.ex = tr.endU; ob.ey = tr.endV; }
      } else if (tr.det == 0) {
        if (tr.view == 0) { ob.rx = tr.rootU; ob.tx = tr.tu; ob.ex = tr.endU; }
        else { ob.ry = tr.rootU; ob.ty = tr.tu; ob.ey = tr.endU; }
      } else {
        if (tr.view == 0) { uU = tr.rootU; tU = tr.tu; eU = tr.endU; }
        else { uV = tr.rootU; tV = tr.tu; eV = tr.endU; }
      }
    }
    // MTC stereo: s_U = x - y tan, s_V = x + y tan
    if (!std::isnan(uU) && !std::isnan(uV) && par.tanStereo != 0.0) {
      ob.rx = 0.5 * (uU + uV); ob.ry = (uV - uU) / (2 * par.tanStereo);
      ob.tx = 0.5 * (tU + tV); ob.ty = (tV - tU) / (2 * par.tanStereo);
      ob.ex = 0.5 * (eU + eV); ob.ey = (eV - eU) / (2 * par.tanStereo);
    }
  }

  // --- 3. across detectors (union-find) ------------------------------------
  std::vector<int> up(objs.size());
  std::iota(up.begin(), up.end(), 0);
  auto find = [&](int a) { while (up[a] != a) a = up[a] = up[up[a]]; return a; };
  for (std::size_t b = 0; b < objs.size(); ++b) {
    const Obj& B = objs[b];
    if (B.det == 0) continue;
    int best = -1;
    double bestD = std::numeric_limits<double>::infinity();
    for (std::size_t a = 0; a < objs.size(); ++a) {
      const Obj& A = objs[a];
      if (A.det >= B.det || A.last >= B.first) continue;
      if (B.first - A.last > 1 && B.firstDepth - A.lastDepth > par.arbor.depthX0) continue;
      // A's end extrapolated along its trunk to B's start
      const double dz = B.rootZ - A.endZ;
      double d2 = 0.0;
      int n = 0;
      if (!std::isnan(A.ex) && !std::isnan(B.rx)) {
        const double px = A.ex + (std::isnan(A.tx) ? 0.0 : A.tx * dz);
        d2 += (px - B.rx) * (px - B.rx); ++n;
      }
      if (!std::isnan(A.ey) && !std::isnan(B.ry)) {
        const double py = A.ey + (std::isnan(A.ty) ? 0.0 : A.ty * dz);
        d2 += (py - B.ry) * (py - B.ry); ++n;
      }
      if (n == 0) continue;
      const double d = std::sqrt(d2);
      if (d < par.chainRadiusRm * par.rm[B.det] && d < bestD) { bestD = d; best = static_cast<int>(a); }
    }
    if (best >= 0) up[find(static_cast<int>(b))] = find(best);
  }

  // --- labels: objects -> clusters, layer clusters by majority energy -------
  std::map<int, int> labelOfRoot;
  std::vector<int> objLabel(objs.size(), -1);
  for (std::size_t o = 0; o < objs.size(); ++o) {
    const int r = find(static_cast<int>(o));
    auto [it, fresh] = labelOfRoot.try_emplace(r, out.nClusters);
    if (fresh) { ++out.nClusters; out.roots.emplace_back(); }
    objLabel[o] = it->second;
    // the cluster's root is its most upstream object's
    Root& R = out.roots[it->second];
    if (std::isnan(R.z) || objs[o].rootZ < R.z) {
      R.z = objs[o].rootZ; R.x = objs[o].rx; R.y = objs[o].ry;
      R.tx = objs[o].tx; R.ty = objs[o].ty;
    }
  }
  std::vector<std::map<int, double>> eByLabel(nLayerClusters);
  for (std::size_t i = 0; i < hits.size(); ++i) {
    const int t = treeOfHit[i];
    if (t < 0 || hits[i].lc < 0 || hits[i].lc >= nLayerClusters) continue;
    eByLabel[hits[i].lc][objLabel[objOfTree[t]]] += hits[i].energy;
  }
  for (int c = 0; c < nLayerClusters; ++c) {
    if (eByLabel[c].empty()) continue;
    out.lcLabel[c] = std::max_element(eByLabel[c].begin(), eByLabel[c].end(),
                                      [](const auto& a, const auto& b) {
                                        return a.second < b.second; })->first;
  }
  return out;
}

}  // namespace snd::arborhits
