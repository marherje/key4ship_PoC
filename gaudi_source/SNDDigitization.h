#pragma once

#include <cmath>
#include <cstdint>
#include <random>

// ---------------------------------------------------------------------------
// Minimal digitization of the SND hits: one smearing per readout technology
// and a MIP threshold, applied to a cell's summed deposit.
//
//   * silicon (SiTarget strips, SiPad pads): the deposit in MIPs plus a
//     Gaussian electronic noise of NoiseMIP (0.1 MIP: S/N ~ 10);
//   * scintillating fibres (MTC SciFi U/V) and scintillator tiles (MTC):
//     photoelectron statistics, Npe ~ Poisson(E/MIP x PEPerMIP), read back as
//     Npe / PEPerMIP MIPs (16 p.e./MIP for the fibres, 20 for the tiles);
//   * every hit below ThresholdMIP after smearing is dropped.
//
// 1 MIP is the Landau most probable deposit of the plane's active layer (the
// value SNDCaloHitBuilder converts with), so the cut means the same thing in
// the digitizer and in the PFA. No noise-only hits are added in empty cells:
// with a 0.5 MIP cut and 0.1 MIP noise they are a 5 sigma fluctuation.
// ---------------------------------------------------------------------------

namespace snd::digi {

enum class Tech : int { Silicon = 0, SciFi = 1, Scint = 2 };

struct Params {
  double thresholdMip = 0.5;
  double siNoiseMip = 0.1;
  double scifiPePerMip = 16.0;
  double scintPePerMip = 20.0;
};

// Deterministic per (seed, event, cell): the same input gives the same hits,
// whatever the order the cells are visited in.
inline std::mt19937_64 engine(uint64_t seed, uint64_t event, uint64_t cellID) {
  uint64_t h = seed ^ 0x9E3779B97F4A7C15ULL;
  for (uint64_t v : {event, cellID}) {
    h ^= v + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
    h *= 0xBF58476D1CE4E5B9ULL;
    h ^= h >> 31;
  }
  return std::mt19937_64(h);
}

// Digitized deposit in MIPs of a cell that received eMip MIPs; < 0 when the
// hit does not survive the threshold.
inline double digitize(double eMip, Tech tech, const Params& p,
                       std::mt19937_64& rng) {
  double out = eMip;
  if (tech == Tech::Silicon) {
    if (p.siNoiseMip > 0.0)
      out += std::normal_distribution<double>(0.0, p.siNoiseMip)(rng);
  } else {
    const double pe = tech == Tech::SciFi ? p.scifiPePerMip : p.scintPePerMip;
    if (pe > 0.0) {
      const double mean = eMip * pe;
      // Poisson for a modest mean, Gaussian beyond (same moments).
      const double npe =
          mean < 1000.0
              ? static_cast<double>(std::poisson_distribution<long>(mean)(rng))
              : std::normal_distribution<double>(mean, std::sqrt(mean))(rng);
      out = npe / pe;
    }
  }
  return out >= p.thresholdMip ? out : -1.0;
}

}  // namespace snd::digi
