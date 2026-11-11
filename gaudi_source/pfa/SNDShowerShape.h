#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// ---------------------------------------------------------------------------
// Shower-shape variables of an SND 3D cluster, and its axis.
//
// Ported from the SiW-ECAL test-beam analysis (siwecal-tb2026,
// k4SiWEcalReco/EcalShowerVars.h: EcalShowerVariables), keeping its variable
// names where the meaning carries over, so what is known from the beam test
// about e/pi/mu reads the same here. What changes, and why:
//
//   * one cluster, not one event: the test beam has one particle per event,
//     a neutrino interaction has many;
//   * transverse quantities are measured from the cluster's AXIS, not from
//     (bar_x, bar_y): SND showers come in at hundreds of mrad;
//   * depths are in radiation lengths (and lambda_I) from the cluster's first
//     layer, not layer indices, and transverse distances are in effective
//     Moliere radii of the detector's stack: a layer or a millimetre means a
//     different thing in every MOBO variant, an X0 or an R_M does not;
//   * the SiTarget and the MTC SciFi measure one coordinate per plane, so
//     every transverse quantity is built from 1D residuals (a 2D cell gives
//     two of them).
//
// The axis is fitted on the hits, view by view: per (layer, view), the
// energy-weighted barycentre of the hits within a core window around the
// current axis, the window shrinking from 3 to 1 to 0.3 R_M; a straight line
// x(z), y(z) through those barycentres, where an X strip constrains x, a Y
// strip y, an MTC stereo strip x -+ y tan(a) and a 2D cell both. Measured on
// electron guns (2026-10-21) it gives 68/38/18 mrad per projection at
// 2/5/20 GeV, half of what a fit through paired layer points does; the start
// of an EM shower is not seen better than that, because 1 X0 of tungsten lies
// in front of every silicon plane. Cells wider than R_M (the MTC tiles) do
// not enter the fit: they cannot place a shower core.
// ---------------------------------------------------------------------------

namespace snd::shape {

struct Hit {
  int    det = 0;          // 0 = SiTarget, 1 = SiPad, 2 = MTC
  int    view = 0;         // 0 = X/U, 1 = Y/V, 2 = 2D
  int    layer = 0;        // index in the beam-ordered layer sequence
  double x = 0.0, y = 0.0, z = 0.0;   // as stored: 1D views carry their
                                      // measured coordinate in x (X, U, V)
                                      // or y (SiTarget Y)
  double energy = 0.0;     // [GeV]
  double mips = 0.0;
  double pitchX = 0.0, pitchY = 0.0;  // cell size along x / y [mm]
};

struct Axis {
  bool   ok = false;
  double z0 = 0.0, x0 = 0.0, y0 = 0.0;   // point at z0
  double tx = 0.0, ty = 0.0;             // dx/dz, dy/dz
  // Uncertainty of the slopes, from the fit: residual scatter x the
  // diagonal of the inverse normal matrix (infinite if not fitted).
  double sigTx = std::numeric_limits<double>::infinity();
  double sigTy = std::numeric_limits<double>::infinity();
  double xAt(double z) const { return x0 + tx * (z - z0); }
  double yAt(double z) const { return y0 + ty * (z - z0); }
};

// One 1D measurement of a hit: m = a x(z) + b y(z), with the cell size along
// it.
struct Meas {
  double a, b, m, pitch;
};

inline void measurementsOf(const Hit& h, double tanStereo,
                           std::vector<Meas>& out) {
  out.clear();
  if (h.view == 2) {
    out.push_back({1.0, 0.0, h.x, h.pitchX});
    out.push_back({0.0, 1.0, h.y, h.pitchY});
  } else if (h.det == 0) {
    if (h.view == 0) out.push_back({1.0, 0.0, h.x, h.pitchX});
    else out.push_back({0.0, 1.0, h.y, h.pitchY});
  } else {
    // MTC SciFi: s_U = x - y tan(a), s_V = x + y tan(a), stored in x.
    out.push_back({1.0, h.view == 0 ? -tanStereo : tanStereo, h.x, h.pitchX});
  }
}

inline double residual(const Meas& q, const Axis& ax, double z) {
  return q.m - (q.a * ax.xAt(z) + q.b * ax.yAt(z));
}

// Solves the 4x4 weighted least squares for (x0, tx, y0, ty).
inline bool solve4(std::array<std::array<double, 5>, 4> M, double out[4]) {
  for (int c = 0; c < 4; ++c) {
    int piv = c;
    for (int r = c + 1; r < 4; ++r)
      if (std::abs(M[r][c]) > std::abs(M[piv][c])) piv = r;
    if (std::abs(M[piv][c]) < 1e-12) return false;
    std::swap(M[c], M[piv]);
    for (int r = 0; r < 4; ++r) {
      if (r == c) continue;
      const double f = M[r][c] / M[c][c];
      for (int k = c; k < 5; ++k) M[r][k] -= f * M[c][k];
    }
  }
  for (int c = 0; c < 4; ++c) out[c] = M[c][4] / M[c][c];
  return true;
}

inline Axis fitAxis(const std::vector<Hit>& hits, const Axis& seed,
                    const std::array<double, 3>& rm, double tanStereo) {
  Axis ax = seed;
  if (hits.empty()) return ax;
  double z0 = std::numeric_limits<double>::infinity();
  for (const auto& h : hits) z0 = std::min(z0, h.z);
  ax.x0 = ax.xAt(z0); ax.y0 = ax.yAt(z0); ax.z0 = z0;
  ax.ok = false;

  std::vector<Meas> qs;
  for (double k : {3.0, 1.0, 0.3}) {
    // (layer, det, view, a, b) -> sum E m, sum E, sum E z
    std::map<std::tuple<int, int, int, double, double>,
             std::array<double, 3>> groups;
    for (const auto& h : hits) {
      measurementsOf(h, tanStereo, qs);
      for (const auto& q : qs) {
        if (q.pitch > rm[h.det]) continue;        // cannot place a core
        if (std::abs(residual(q, ax, h.z)) > k * rm[h.det]) continue;
        auto& g = groups[{h.layer, h.det, h.view, q.a, q.b}];
        g[0] += h.energy * q.m; g[1] += h.energy; g[2] += h.energy * h.z;
      }
    }
    std::array<std::array<double, 5>, 4> M{};
    int nx = 0, ny = 0;
    for (const auto& [key, g] : groups) {
      if (g[1] <= 0.0) continue;
      const double a = std::get<3>(key), b = std::get<4>(key);
      const double z = g[2] / g[1] - z0, m = g[0] / g[1], w = g[1];
      const double row[4] = {a, a * z, b, b * z};
      for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) M[i][j] += w * row[i] * row[j];
        M[i][4] += w * row[i] * m;
      }
      if (a != 0.0) ++nx;
      if (b != 0.0) ++ny;
    }
    double p[4];
    if (nx < 2 || ny < 2 || !solve4(M, p)) break;
    ax.x0 = p[0]; ax.tx = p[1]; ax.y0 = p[2]; ax.ty = p[3];
    ax.ok = true;

    // Slope uncertainties: the groups are weighted by energy, so take each
    // group's variance as s^2 * wbar / w, with s^2 the weighted residual
    // variance (N - 4 degrees of freedom); then Cov = s^2 wbar M^-1.
    double sw = 0.0, swr2 = 0.0;
    int ng = 0;
    for (const auto& [key, g] : groups) {
      if (g[1] <= 0.0) continue;
      const double a = std::get<3>(key), b = std::get<4>(key);
      const double z = g[2] / g[1] - z0, m = g[0] / g[1], w = g[1];
      const double r = m - (a * (p[0] + p[1] * z) + b * (p[2] + p[3] * z));
      sw += w; swr2 += w * r * r; ++ng;
    }
    ax.sigTx = ax.sigTy = std::numeric_limits<double>::infinity();
    if (ng > 4 && sw > 0.0) {
      const double s2wbar = swr2 / sw * ng / (ng - 4.0) * (sw / ng);
      for (int k : {1, 3}) {
        auto Mk = M;
        for (int r = 0; r < 4; ++r) Mk[r][4] = r == k ? 1.0 : 0.0;
        double inv[4];
        if (solve4(Mk, inv) && inv[k] > 0.0)
          (k == 1 ? ax.sigTx : ax.sigTy) = std::sqrt(s2wbar * inv[k]);
      }
    }
  }
  return ax;
}

// The slopes combined with a Gaussian prior centred on the beam axis, of
// width sigmaPrior [rad] per projection: each slope is shrunk by
// sigmaPrior^2 / (sigmaPrior^2 + sigma^2). A well-measured slope stays as
// fitted; one the readout barely constrains (the y of a small-angle stereo
// stack) falls back towards the beam. The prior is the angular spread of the
// beam's interaction products, a property of the beam, not of the detector.
inline Axis withBeamPrior(Axis ax, double sigmaPrior) {
  if (!ax.ok || sigmaPrior <= 0.0) return ax;
  const double p2 = sigmaPrior * sigmaPrior;
  auto shrink = [&](double t, double sig) {
    if (!std::isfinite(sig)) return 0.0;
    return t * p2 / (p2 + sig * sig);
  };
  ax.tx = shrink(ax.tx, ax.sigTx);
  ax.ty = shrink(ax.ty, ax.sigTy);
  return ax;
}

// The ONSET of a cluster: its hits in the first onsetX0 radiation lengths
// from its most upstream layer, extended to at least minLayers layers. An
// electromagnetic shower keeps its direction in its first radiation lengths;
// further down, its secondaries spread it and the coarse layers of a later
// stack pull its fit. depthX0: cumulative depth of each layer of the
// sequence (DD4hep).
inline std::vector<Hit> onsetHits(const std::vector<Hit>& hits,
                                  const std::vector<double>& depthX0,
                                  double onsetX0, int minLayers) {
  auto depth = [&](int l) {
    return l >= 0 && l < static_cast<int>(depthX0.size()) ? depthX0[l] : 0.0;
  };
  std::vector<int> layers;
  for (const auto& h : hits) layers.push_back(h.layer);
  std::sort(layers.begin(), layers.end());
  layers.erase(std::unique(layers.begin(), layers.end()), layers.end());
  if (layers.empty()) return {};
  const double d0 = depth(layers.front());
  int last = layers.front();
  for (std::size_t k = 0; k < layers.size(); ++k) {
    if (depth(layers[k]) - d0 > onsetX0 && static_cast<int>(k) >= minLayers) break;
    last = layers[k];
  }
  std::vector<Hit> out;
  for (const auto& h : hits)
    if (depth(h.layer) <= depth(last)) out.push_back(h);
  return out;
}

// Names of the variables compute() returns, in order.
inline const std::vector<std::string>& names() {
  static const std::vector<std::string> kNames = {
      "nhit", "energy", "mips", "e_over_nhit", "n_layers_hit",
      "first_X0", "first_lambda",
      "zbary_X0", "shower_max_X0", "shower_length_X0",
      "frac_E_X0_0_2", "frac_E_X0_2_5", "frac_E_X0_5_10", "frac_E_X0_10_20",
      "frac_E_X0_20_inf",
      "mip_likeness", "transverse_rms_RM", "r90_RM", "fractal_dimension",
      "axis_fitted"};
  return kNames;
}

// depthX0 / depthLambda: cumulative depth of every layer of the sequence
// from the front of the detector. rm: effective Moliere radius per detector.
inline std::vector<double> compute(const std::vector<Hit>& hits,
                                   const Axis& ax,
                                   const std::vector<double>& depthX0,
                                   const std::vector<double>& depthLambda,
                                   const std::array<double, 3>& rm,
                                   double tanStereo) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> v(names().size(), nan);
  if (hits.empty()) return v;

  struct Layer {
    double e = 0.0, mips = 0.0;
    std::map<int, int> nhitView;
    int det = 0;
  };
  std::map<int, Layer> layers;
  double eTot = 0.0, mipTot = 0.0;
  for (const auto& h : hits) {
    auto& L = layers[h.layer];
    L.e += h.energy; L.mips += h.mips; L.det = h.det;
    ++L.nhitView[h.view];
    eTot += h.energy; mipTot += h.mips;
  }
  auto depth = [&](int l) {
    return (l >= 0 && l < static_cast<int>(depthX0.size())) ? depthX0[l] : nan;
  };
  const int l0 = layers.begin()->first, l1 = layers.rbegin()->first;
  const double d0 = depth(l0);

  v[0] = static_cast<double>(hits.size());
  v[1] = eTot;
  v[2] = mipTot;
  v[3] = eTot / static_cast<double>(hits.size());
  v[4] = static_cast<double>(layers.size());
  v[5] = d0;
  v[6] = (l0 >= 0 && l0 < static_cast<int>(depthLambda.size()))
             ? depthLambda[l0] : nan;
  if (eTot > 0.0) {
    double zb = 0.0, eMax = -1.0, dMax = 0.0;
    static const double kEdges[] = {0.0, 2.0, 5.0, 10.0, 20.0};
    double prof[5] = {0, 0, 0, 0, 0};
    for (const auto& [l, L] : layers) {
      const double d = depth(l) - d0;
      zb += L.e * d;
      if (L.e > eMax) { eMax = L.e; dMax = d; }
      int bin = 4;
      for (int b = 1; b < 5; ++b)
        if (d < kEdges[b]) { bin = b - 1; break; }
      prof[bin] += L.e;
    }
    v[7] = zb / eTot;
    v[8] = dMax;
    for (int b = 0; b < 5; ++b) v[10 + b] = prof[b] / eTot;
  }
  v[9] = depth(l1) - d0;

  // MIP-likeness: fraction of layers that look like one particle crossing
  // them -- at most two hits in every view, at most 2.5 MIPs per view.
  {
    int mipLike = 0;
    for (const auto& [l, L] : layers) {
      int maxHits = 0;
      for (const auto& [view, n] : L.nhitView) maxHits = std::max(maxHits, n);
      const double nViews = static_cast<double>(L.nhitView.size());
      if (maxHits <= 2 && L.mips / std::max(1.0, nViews) <= 2.5) ++mipLike;
    }
    v[15] = static_cast<double>(mipLike) / static_cast<double>(layers.size());
  }

  // Transverse spread, 1D residuals to the axis in R_M, energy-weighted.
  std::vector<Meas> qs;
  if (ax.ok) {
    std::vector<std::pair<double, double>> rw;   // (|r| / R_M, weight)
    double s2 = 0.0, sw = 0.0;
    for (const auto& h : hits) {
      measurementsOf(h, tanStereo, qs);
      for (const auto& q : qs) {
        if (q.pitch > rm[h.det] || rm[h.det] <= 0.0) continue;
        const double r = std::abs(residual(q, ax, h.z)) / rm[h.det];
        const double w = h.energy / static_cast<double>(qs.size());
        rw.push_back({r, w});
        s2 += w * r * r; sw += w;
      }
    }
    if (sw > 0.0) {
      v[16] = std::sqrt(s2 / sw);
      std::sort(rw.begin(), rw.end());
      double c = 0.0;
      for (const auto& [r, w] : rw) {
        c += w;
        if (c >= 0.9 * sw) { v[17] = r; break; }
      }
    }
  }

  // Fractal dimension (CALICE, Ruan et al., PRL 112 (2014) 012001): cells of
  // each (layer, view) regrouped a x a at a = 2, 4, 8, 16; FD = <log(N1/Na) /
  // log a> + 1. A track gives 1, a dense EM shower well above.
  {
    std::set<std::tuple<int, int, int, long, long>> base;
    for (const auto& h : hits) {
      measurementsOf(h, tanStereo, qs);
      long i0 = 0, i1 = 0;
      if (qs.empty() || qs[0].pitch <= 0.0) continue;
      i0 = static_cast<long>(std::floor(qs[0].m / qs[0].pitch));
      if (qs.size() > 1 && qs[1].pitch > 0.0)
        i1 = static_cast<long>(std::floor(qs[1].m / qs[1].pitch));
      base.insert({h.layer, h.det, h.view, i0, i1});
    }
    const double n1 = static_cast<double>(base.size());
    double sum = 0.0;
    int n = 0;
    for (int a : {2, 4, 8, 16}) {
      std::set<std::tuple<int, int, int, long, long>> sc;
      auto fdiv = [a](long i) {
        return i >= 0 ? i / a : -((-i + a - 1) / a);
      };
      for (const auto& [l, d, vw, i0, i1] : base)
        sc.insert({l, d, vw, fdiv(i0), fdiv(i1)});
      if (!sc.empty() && n1 > 0.0) {
        sum += std::log(n1 / static_cast<double>(sc.size())) / std::log(a);
        ++n;
      }
    }
    if (n > 0) v[18] = sum / n + 1.0;
  }
  v[19] = ax.ok ? 1.0 : 0.0;
  return v;
}

}  // namespace snd::shape
