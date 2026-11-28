"""The metrics of a trial: what is measured, and what is computed.

Split deliberately in two, because the two halves want to run in different
places:

* `analytic_metrics` is a pure function of the resolved geometry constants —
  cost, silicon area, tungsten mass, channel count. No simulation, no ROOT, no
  worker node: the driver can evaluate it in microseconds, which also makes it
  testable against numbers worked out by hand.
* `hit_metrics` reads the RNTuples the analysis chain produced, so it needs ROOT
  and runs on the worker as part of the payload.

Every run records *everything* it can, not just the objectives. Which subset is
optimized is a config decision (`ObjectiveSpec`), so adding an objective later
must never mean re-running the campaign.

Stdlib-only at import time on purpose: the payload imports this module by path
with the bare key4hep python, which has no torch and no mobo package installed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

# Density of tungsten. The absorber is not pure W in reality, but the whole
# point of a proxy cost is to rank designs, and every design pays the same
# alloy correction.
RHO_W_G_CM3 = 19.3

# RNTuple names written by job5_rntuple.py, and the metric each becomes.
HIT_CONTAINERS = {
    "SiPad": "nhits_sipad",
    "SiTarget": "nhits_sitarget",
    "MTCSciFi": "nhits_mtcscifi",
    "MTCScint": "nhits_mtcscint",
}


# Track RNTuples written by job5_rntuple_seq.py, and the metric suffix each
# becomes. GlobalTracks first: it is the one `eff_track` is defined on.
TRACK_CONTAINERS = {
    "GlobalTracks": "global",
    "SiTargetTracks": "sitarget",
    "SiPadTracks": "sipad",
    "MTCTracks": "mtc",
}


@dataclass(frozen=True)
class CostModel:
    """Coefficients of the proxy cost, in k€ per unit.

    Order-of-magnitude figures for detector-grade silicon and for tungsten;
    what matters is that they are explicit and configurable, since the trade-off
    the optimizer finds is a direct consequence of their ratio.
    """

    si_per_m2: float = 30.0  # k€ / m² of silicon sensor
    w_per_kg: float = 0.1  # k€ / kg of tungsten
    rho_w_g_cm3: float = RHO_W_G_CM3

    @classmethod
    def from_config(cls, cfg: Any) -> CostModel:
        if cfg is None:
            return cls()
        fields = set(cls.__dataclass_fields__)
        return cls(**{k: float(v) for k, v in dict(cfg).items() if k in fields})


# ── the analytic half ────────────────────────────────────────────────────────


def silicon_areas_m2(c: dict[str, float]) -> dict[str, float]:
    """Silicon *sensor* area per detector, in m².

    Sensor area, not envelope area: what is paid for is the wafers, and the
    inactive border between them is not silicon. In SiTarget every layer carries
    two sensor planes (one measuring x, one measuring y), in SiPad one.
    """
    sipad_plane = (c["SiPad_NASUsX"] * c["SiPad_NWafersX"] * c["SiPad_WaferSizeX"]) * (
        c["SiPad_NASUsY"] * c["SiPad_NWafersY"] * c["SiPad_WaferSizeY"]
    )
    sitarget_plane = (c["SiTarget_ncols"] * c["SiTarget_sensor_width"]) * (
        c["SiTarget_nrows"] * c["SiTarget_sensor_height"]
    )
    return {
        "sipad": c["SiPad_NLayers"] * sipad_plane / 1e6,
        "sitarget": 2.0 * c["SiTarget_NLayers"] * sitarget_plane / 1e6,
    }


def tungsten_masses_kg(
    c: dict[str, float], rho_g_cm3: float = RHO_W_G_CM3
) -> dict[str, float]:
    """Absorber mass per detector, in kg.

    The absorber spans the full transverse envelope of its detector (it is a
    plate, not a tiling of sensors), so this uses the envelope dimensions.
    """
    sipad_volume = (
        c["SiPad_NLayers"] * c["SiPad_WThickness"] * c["SiPad_dim_x"] * c["SiPad_dim_y"]
    )
    sitarget_volume = (
        c["SiTarget_NLayers"]
        * c["SiTarget_WThickness"]
        * c["SiTarget_env_width"]
        * c["SiTarget_env_height"]
    )
    # mm^3 -> cm^3 (/1000), g -> kg (/1000)
    return {
        "sipad": sipad_volume / 1e3 * rho_g_cm3 / 1e3,
        "sitarget": sitarget_volume / 1e3 * rho_g_cm3 / 1e3,
    }


def channel_counts(c: dict[str, float]) -> dict[str, float]:
    """Readout channels per detector.

    SiPad: one pad per cell of the segmentation, over the whole plane.
    SiTarget: strips per sensor, times the sensor grid, times two planes per
    layer — the x-measuring plane is striped across the sensor width and the
    y-measuring one across its height.
    """
    sipad = c["SiPad_NLayers"] * c["SiPad_NcellsX"] * c["SiPad_NcellsY"]
    pitch = c["SiTarget_strip_pitch"]
    strips_x = math.floor(c["SiTarget_sensor_width"] / pitch)
    strips_y = math.floor(c["SiTarget_sensor_height"] / pitch)
    sensors = c["SiTarget_ncols"] * c["SiTarget_nrows"]
    sitarget = c["SiTarget_NLayers"] * sensors * (strips_x + strips_y)
    return {"sipad": float(sipad), "sitarget": float(sitarget)}


def analytic_metrics(
    c: dict[str, float], cost: CostModel | None = None
) -> dict[str, float]:
    """Everything derivable from the geometry alone, for one variant."""
    cost = cost or CostModel()
    areas = silicon_areas_m2(c)
    masses = tungsten_masses_kg(c, cost.rho_w_g_cm3)
    channels = channel_counts(c)

    si_area = areas["sipad"] + areas["sitarget"]
    w_mass = masses["sipad"] + masses["sitarget"]
    return {
        "cost_proxy": cost.si_per_m2 * si_area + cost.w_per_kg * w_mass,
        "si_area_m2": si_area,
        "si_area_sipad_m2": areas["sipad"],
        "si_area_sitarget_m2": areas["sitarget"],
        "w_mass_kg": w_mass,
        "w_mass_sipad_kg": masses["sipad"],
        "w_mass_sitarget_kg": masses["sitarget"],
        "n_channels": channels["sipad"] + channels["sitarget"],
        "n_channels_sipad": channels["sipad"],
        "n_channels_sitarget": channels["sitarget"],
        "sipad_nlayers": float(c["SiPad_NLayers"]),
        "sitarget_nlayers": float(c["SiTarget_NLayers"]),
    }


# ── the measured half ────────────────────────────────────────────────────────


def count_entries(path: str, container: str) -> int:
    """Rows of one RNTuple. Same call `compute_fom.py` makes."""
    import gc

    import ROOT

    reader = ROOT.RNTupleReader.Open(container, path)
    n = int(reader.GetNEntries())
    # See distinct_events() for why the reader is released by hand.
    del reader
    gc.collect()
    return n


def distinct_events(path: str, container: str) -> set[int]:
    """The set of event indices in which `container` has at least one row.

    `window_id` is the event index every RNTuple written by EDM4HEP2RNTuple
    carries (the name is historical: one event is one time window). Read
    through GetView rather than RDataFrame, which this ROOT build does not
    expose for RNTuple.
    """
    import gc

    import ROOT

    reader = ROOT.RNTupleReader.Open(container, path)
    view = reader.GetView["std::int32_t"]("window_id")
    events = {int(view(i)) for i in reader.GetEntryRange()}
    # Released by hand, and this is NOT tidiness. Left to the interpreter, the
    # view and its reader are torn down after ROOT has already dismantled
    # itself, and RColumn's destructor segfaults: the payload then dies with
    # signal 129 AFTER computing correct metrics but BEFORE writing its DONE
    # sentinel, which the loop reports as a lost trial. Measured on ROOT 6.38.
    del view
    del reader
    gc.collect()
    return events


def track_metrics(
    path: str, nevents: int, containers: dict[str, str] | None = None
) -> dict[str, float]:
    """Track counts and the per-event tracking efficiency.

    `eff_track` -- the fraction of events holding at least one GlobalTrack --
    is the quantity this project has used throughout as "did we reconstruct
    anything at all", and the one an optimization over GENIE events wants:
    a neutrino interaction either yields a track or it does not, and counting
    tracks instead would reward hadronic showers that fragment into many short
    segments.

    The denominator is the REQUESTED event count, not the number observed.
    Every trial replays the same HepMC primaries, so the denominator is a
    constant across the campaign and cannot bias the ranking; using an observed
    count instead would silently rescale a trial whose simulation was truncated.
    `hit_metrics` records `n_events_seen` next to it, so a trial whose
    simulation was truncated is visible rather than looking like a bad geometry.
    """
    containers = containers or TRACK_CONTAINERS
    metrics: dict[str, float] = {}
    for ntuple, key in containers.items():
        try:
            metrics["ntracks_" + key] = float(count_entries(path, ntuple))
            metrics["nevents_with_" + key] = float(len(distinct_events(path, ntuple)))
        except Exception:  # noqa: BLE001 - an absent RNTuple is not an error here
            continue
    if "nevents_with_global" in metrics and nevents > 0:
        metrics["eff_track"] = metrics["nevents_with_global"] / float(nevents)
    return metrics


def hit_metrics(path: str, containers: dict[str, str] | None = None) -> dict[str, float]:
    """Hit counts from a ShipHits.root. Missing containers are simply absent.

    A missing SiPad is not silently zero: it would look like a legitimately bad
    geometry to the optimizer, when in fact the analysis chain broke. The caller
    (the payload) checks that the objective it needs is present.
    """
    containers = containers or HIT_CONTAINERS
    metrics: dict[str, float] = {}
    seen: set[int] = set()
    for ntuple, key in containers.items():
        try:
            metrics[key] = float(count_entries(path, ntuple))
            seen |= distinct_events(path, ntuple)
        except Exception:  # noqa: BLE001 - an absent RNTuple is not an error here
            continue
    # Truncation detector, and it has to be built on HITS rather than on tracks:
    # the last events of a run routinely yield no track at all, so the highest
    # event index among the track RNTuples undercounts even on a complete run.
    # Every simulated event deposits something somewhere, so the hit containers
    # do see the full range.
    if seen:
        metrics["n_events_seen"] = float(max(seen) + 1)
    return metrics


# ── the SND-PFA (phase 5.2) ──────────────────────────────────────────────────

# EventPFA columns pfa_metrics needs, by RNTuple type.
_PFA_INT_COLS = ("flavour_true", "is_cc", "n_muon_cand", "muon_matched")
_PFA_FLOAT_COLS = (
    "E_nu_true", "E_had_true", "p_mu_true", "p_mu_reco",
    "E_had_reco", "E_had_reco_mtc", "E_nu_reco",
)
# Read if present: a ShipPFA.root written before the electron-direction columns
# existed (2026-10-23), or before the vertex / shower-direction / missing-p_T
# ones, still gives every other metric.
_PFA_OPT_INT_COLS = ("e_cluster_found", "vtx_source")
_PFA_OPT_FLOAT_COLS = ("e_dtheta_mrad", "vtx_true_z", "vtx_reco_z",
                       "shw_hits_dtheta_mrad", "ptmiss_hits", "ptmiss_true",
                       "vtx_true_x", "vtx_true_y", "vtx_reco_x", "vtx_reco_y")
# The transverse vertex columns, for the *xy* plate metrics (absent: no such metrics).
_XY_COLS = ("vtx_true_x", "vtx_true_y", "vtx_reco_x", "vtx_reco_y")
# A good vertex is also within this distance of the truth in x, y [mm]. 2 mm by decision
# (2026-11-24): over b10g it keeps 51-82 % of the good events, more at thin W, and the
# nu_tau physics needs the transverse vertex. Δr_xy q68 there is 0.6-3.4 mm, ~ W.
VTX_XY_CUT_MM = 2.0
# What the SiTarget-vertex metrics need (see pfa_metrics_from_columns).
_SI_COLS = ("vtx_source", "vtx_true_z", "vtx_reco_z", "shw_hits_dtheta_mrad",
            "ptmiss_hits", "ptmiss_true")


def _median(xs: list[float]) -> float:
    if not xs:
        return math.nan
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def _sigma68(xs: list[float]) -> float:
    """Half the 16-84 % spread: the resolution, blind to the tails."""
    if len(xs) < 3:
        return math.nan
    s = sorted(xs)
    return 0.5 * (s[int(0.84 * (len(s) - 1))] - s[int(0.16 * (len(s) - 1))])


def _quantile(xs: list[float], q: float) -> float:
    """The q quantile, with the index convention of _sigma68."""
    if len(xs) < 3:
        return math.nan
    s = sorted(xs)
    return s[int(q * (len(s) - 1))]


def read_columns(
    path: str, container: str, ints: tuple[str, ...], floats: tuple[str, ...]
) -> dict[str, list[float]]:
    """Whole columns of one RNTuple, through GetView (see distinct_events)."""
    import gc

    import ROOT

    reader = ROOT.RNTupleReader.Open(container, path)
    cols: dict[str, list[float]] = {}
    for kind, names in (("std::int32_t", ints), ("float", floats)):
        for name in names:
            view = reader.GetView[kind](name)
            cols[name] = [float(view(i)) for i in reader.GetEntryRange()]
            del view
    del reader
    gc.collect()
    return cols


def pfa_metrics_from_columns(
    c: dict[str, list[float]], zrange: tuple[float, float] | None = None,
    fid: tuple[float, float] | None = None, si_pitch: float | None = None,
) -> dict[str, float]:
    """The PFA metrics of one trial, from the EventPFA columns.

    Split from the reading so the definitions can be tested on rows written by
    hand. They are those of the phase-3.3 / 4.2 validation scripts
    (Optimization/Analysis/pfa/muon_perf.py, enu_perf.py):

      eff_muon_id   nu_mu CC whose primary muon a MuonCandidate is / nu_mu CC
      fake_muon_nc  NC with any MuonCandidate / NC (fake_muon_nue: nu_e CC)
      res_pmu       sigma68 of (p_reco - p_true) / p_true, muon found
      dpmu_q68      68 % quantile of |p_reco - p_true| / p_true, muon found: the
                    distance to the truth, width and bias together (objective)
      dtheta_e_q68  68 % quantile of the angle [mrad] between the axis of the
                    primary electron's 3D cluster and the true electron, nu_e CC
                    with such a cluster (objective); eff_e_cluster the fraction
                    of nu_e CC that have one
      bias_ehad     median E_had,reco / E_had,true - 1, nu_mu CC + NC with
                    E_had,true > 50 MeV; res_ehad its sigma68
      res_enu       sigma68 of E_nu,reco / E_nu,true on nu_mu CC (bias_enu
                    its median - 1: the plan's 10 % criterion)
      frac_leak_mtc events of that E_had sample with more than 30 % of the
                    reconstructed E_had in the MTC
      nevents_pfa   EventPFA rows

    With `zrange` (the SiTarget's beam extent [mm]), on the events whose true
    vertex lies in it -- where the tracker's hit vertex works -- and every
    flavour (Optimization/Analysis/pfa/clustering/shower_dir_eval.py):

      n_vtx_si          those events
      vtx_found_si      fraction with a reconstructed vertex
      vtx_frac1mm_si    fraction within 1 mm of the true vertex along the beam,
                        failures counted (objective); vtx_frac5mm_si within 5 mm
      vtx_dz_s68_si     sigma68 of vtx_reco_z - vtx_true_z, vertex found
      shw_dtheta_q68_si 68 % quantile of the shower direction's angle to the
                        true visible system [mrad], every hit but the muon's,
                        reco vertex (objective); eff_shw_si where it is defined
      ptmiss_s68_si     sigma68 of ptmiss_hits - ptmiss_true [GeV], events with
                        the true muon identified or no muon at all (objective)

    With `si_pitch` too (the SiTarget layer pitch [mm], SiTarget_spacing), the
    plate-level view of the same vertex. The hit vertex puts z at the centre of
    the W plate upstream of its first hit plane, and nearly every interaction
    happens in the W, so the vertex is in the CORRECT PLATE exactly when
    |dz| < pitch / 2; within it the error is spread over the plate (~W/sqrt12):

      vtx_frac_plate_si    fraction of the SiTarget events with the vertex in
                           the correct plate, failures counted (statistics an
                           analysis can use: it cannot tell, event by event,
                           where in the plate the interaction was)
      vtx_dz_plate_s68_si  sigma68 of dz on those events: the z resolution of a
                           correctly placed vertex, set by the plate thickness
                           (vtx_dz_s68_si is ~6-7 mm for any W, dominated by
                           wrong plates, so it cannot play this role)
      vtx_frac_useful_si   fraction of the SiTarget events, any flavour, with
                           the vertex in the correct plate AND the shower
                           contained (<= 30 % of its reconstructed energy in
                           the MTC), decided event by event. Times the rate it
                           is n_useful_si_per_1e18pot: a count, so neither
                           removing the MGC (frac_leak_mtc_fid drops with the
                           leaky MGC vertices) nor losing interactions to the
                           MTC can raise it.
      vtx_frac_good_si     of those, the ones also correctly classified
                           (_well_classified: nu_mu CC muon found, no fake
                           muon in NC / nu_e CC, nu_e CC electron found).
                           Times the rate: n_good_si_per_1e18pot. Needs the
                           e_cluster_found column.
      vtx_dr_plate_q68_si  68 % quantile of the transverse distance |r_reco -
                           r_true| on the correct-plate vertices (needs the
                           vtx_{true,reco}_{x,y} columns, as the two below)
      vtx_frac_platexy_si  correct plate AND within VTX_XY_CUT_MM (2 mm) in x, y
      vtx_frac_goodxy_si   vtx_frac_good_si AND within 2 mm in x, y. Times the
                           rate: n_goodxy_si_per_1e18pot.
      mu_purity_si         of the SiTarget events with a muon candidate (nu_tau
                           CC left out), the share that are nu_mu CC with the
                           true muon identified: the cleanliness the MGC buys
                           by stopping hadrons before the MTC, which a count
                           of good events barely sees (a fake costs it one
                           event; it contaminates a nu_mu or tau -> mu sample).

    With `fid` (a beam range [mm], the SiTarget + SiPad for the campaigns that
    drop the interactions in the MTC): frac_fid, the share of events whose true
    vertex lies in it, and every metric above recomputed on those events only,
    suffixed _fid (eff_muon_id_fid, dpmu_q68_fid, shw_dtheta_q68_fid,
    ptmiss_s68_fid, ...).
    """
    n = len(c["is_cc"])
    numu = [i for i in range(n)
            if c["is_cc"][i] == 1 and abs(c["flavour_true"][i]) == 14]
    nue = [i for i in range(n)
           if c["is_cc"][i] == 1 and abs(c["flavour_true"][i]) == 12]
    nc = [i for i in range(n) if c["is_cc"][i] == 0]

    m: dict[str, float] = {"nevents_pfa": float(n)}
    if numu:
        m["eff_muon_id"] = sum(c["muon_matched"][i] for i in numu) / len(numu)
    if nc:
        m["fake_muon_nc"] = sum(1 for i in nc if c["n_muon_cand"][i] > 0) / len(nc)
    if nue:
        m["fake_muon_nue"] = sum(1 for i in nue if c["n_muon_cand"][i] > 0) / len(nue)

    dp = [(c["p_mu_reco"][i] - c["p_mu_true"][i]) / c["p_mu_true"][i]
          for i in numu
          if c["muon_matched"][i] == 1 and c["p_mu_true"][i] > 0
          and c["p_mu_reco"][i] > 0]
    m["res_pmu"] = _sigma68(dp)
    m["dpmu_q68"] = _quantile([abs(x) for x in dp], 0.68)

    if "e_cluster_found" in c and "e_dtheta_mrad" in c and nue:
        dth = [c["e_dtheta_mrad"][i] for i in nue
               if c["e_cluster_found"][i] == 1
               and math.isfinite(c["e_dtheta_mrad"][i])]
        m["eff_e_cluster"] = len(dth) / len(nue)
        m["dtheta_e_q68"] = _quantile(dth, 0.68)

    had = [i for i in numu + nc if c["E_had_true"][i] > 0.05]
    r_had = [c["E_had_reco"][i] / c["E_had_true"][i] for i in had]
    m["bias_ehad"] = _median(r_had) - 1.0
    m["res_ehad"] = _sigma68(r_had)
    leak = [i for i in had if c["E_had_reco"][i] > 0]
    m["frac_leak_mtc"] = (
        sum(1 for i in leak if c["E_had_reco_mtc"][i] / c["E_had_reco"][i] > 0.3)
        / len(leak) if leak else math.nan)

    r_nu = [c["E_nu_reco"][i] / c["E_nu_true"][i]
            for i in numu if c["E_nu_true"][i] > 0]
    m["bias_enu"] = _median(r_nu) - 1.0
    m["res_enu"] = _sigma68(r_nu)

    if zrange is not None and all(k in c for k in _SI_COLS):
        si = [i for i in range(n) if zrange[0] <= c["vtx_true_z"][i] <= zrange[1]]
        m["frac_si"] = len(si) / n if n else math.nan
        m.update(_vertex_region_metrics(c, si, "si", pitch=si_pitch))
        if si:
            # The event-level metrics on the SiTarget interactions alone
            # (eff_muon_id_si, frac_leak_mtc_si, res_ehad_si, ...): a fixed
            # population, so a layout cannot improve them by moving
            # interactions out of the SiTarget, and frac_leak_mtc_si is where
            # the SiPad's containment of SiTarget showers shows up.
            sub = {k: [v[i] for i in si] for k, v in c.items()}
            for k, v in pfa_metrics_from_columns(sub).items():
                m[k + "_si"] = v

    if fid is not None and all(k in c for k in _SI_COLS):
        # Only the interactions inside the fiducial region count: every metric
        # above again on them (suffix _fid), and the vertex / shower / p_T,miss
        # ones too.
        idx = [i for i in range(n) if fid[0] <= c["vtx_true_z"][i] <= fid[1]]
        m["frac_fid"] = len(idx) / n if n else math.nan
        if idx:
            sub = {k: [v[i] for i in idx] for k, v in c.items()}
            for k, v in pfa_metrics_from_columns(sub).items():
                m[k + "_fid"] = v
            m.update(_vertex_region_metrics(sub, list(range(len(idx))), "fid"))
    return m


def _contained(c: dict[str, list[float]], i: int) -> bool:
    """The shower of event i (everything but the muon: hadronic or EM, any
    flavour) keeps at least 70 % of its reconstructed energy out of the MTC --
    the complement of the frac_leak_mtc cut. An event with no shower in truth
    (E_had,true <= 50 MeV) has nothing to leak; one with a true shower but none
    reconstructed is not counted as contained."""
    if not c["E_had_true"][i] > 0.05:
        return True
    e = c["E_had_reco"][i]
    return e > 0 and c["E_had_reco_mtc"][i] / e <= 0.3


def _well_classified(c: dict[str, list[float]], i: int) -> bool:
    """Event i is classified as an analysis needs it.

    * nu_mu CC: its true muon is identified (muon_matched), as eff_muon_id;
    * NC and nu_e CC: no muon candidate at all, as fake_muon_nc / fake_muon_nue
      -- the hadrons the MGC stops before the MTC are what fakes one;
    * nu_e CC also: the primary-electron cluster is found (eff_e_cluster);
    * nu_tau CC: no muon requirement (tau -> mu has a true muon, the others do
      not, and the PFA has no tau tag yet); ~0.2 % of the SiTarget events.
    """
    flav = abs(int(c["flavour_true"][i]))
    if c["is_cc"][i] != 1:
        return c["n_muon_cand"][i] == 0
    if flav == 14:
        return c["muon_matched"][i] > 0
    if flav == 12:
        return c["n_muon_cand"][i] == 0 and c["e_cluster_found"][i] > 0
    return True


def _vertex_region_metrics(c: dict[str, list[float]], idx: list[int],
                           tag: str, pitch: float | None = None) -> dict[str, float]:
    """The vertex, shower-direction and p_T,miss metrics of the events `idx`
    (see pfa_metrics_from_columns), their names suffixed with `tag`; with
    `pitch`, also the plate-level vertex metrics."""
    if not idx:
        return {}
    fin = math.isfinite
    m: dict[str, float] = {"n_vtx_" + tag: float(len(idx))}
    dz = [c["vtx_reco_z"][i] - c["vtx_true_z"][i] for i in idx
          if c["vtx_source"][i] > 0 and fin(c["vtx_reco_z"][i])]
    m["vtx_found_" + tag] = len(dz) / len(idx)
    m["vtx_frac1mm_" + tag] = sum(1 for d in dz if abs(d) < 1.0) / len(idx)
    m["vtx_frac5mm_" + tag] = sum(1 for d in dz if abs(d) < 5.0) / len(idx)
    m["vtx_dz_s68_" + tag] = _sigma68(dz)
    if pitch is not None and pitch > 0:
        plate = [d for d in dz if abs(d) < pitch / 2.0]
        m["vtx_frac_plate_" + tag] = len(plate) / len(idx)
        m["vtx_dz_plate_s68_" + tag] = _sigma68(plate)
        # Correct plate AND contained, event by event, every flavour.
        useful = [i for i in idx
                  if c["vtx_source"][i] > 0 and fin(c["vtx_reco_z"][i])
                  and abs(c["vtx_reco_z"][i] - c["vtx_true_z"][i]) < pitch / 2.0
                  and _contained(c, i)]
        m["vtx_frac_useful_" + tag] = len(useful) / len(idx)
        # ... AND correctly classified: the score of snd_genie_pfa_b10g.
        good = None
        if "e_cluster_found" in c:
            good = [i for i in useful if _well_classified(c, i)]
            m["vtx_frac_good_" + tag] = len(good) / len(idx)
        # The same vertex in the transverse plane: the plate fixes z only.
        if all(k in c for k in _XY_COLS):
            def dr(i):
                return math.hypot(c["vtx_reco_x"][i] - c["vtx_true_x"][i],
                                  c["vtx_reco_y"][i] - c["vtx_true_y"][i])
            on_plate = [i for i in idx
                        if c["vtx_source"][i] > 0 and fin(c["vtx_reco_z"][i])
                        and abs(c["vtx_reco_z"][i] - c["vtx_true_z"][i]) < pitch / 2.0]
            drs = [dr(i) for i in on_plate]
            m["vtx_dr_plate_q68_" + tag] = _quantile([d for d in drs if fin(d)], 0.68)
            m["vtx_frac_platexy_" + tag] = sum(1 for d in drs if d < VTX_XY_CUT_MM) / len(idx)
            if good is not None:
                m["vtx_frac_goodxy_" + tag] = (
                    sum(1 for i in good if dr(i) < VTX_XY_CUT_MM) / len(idx))
    # Muon-tag purity: of the events with a muon candidate, the share that are
    # nu_mu CC with the TRUE muon identified. Impure = NC / nu_e CC with a fake
    # muon (hadrons the MGC did not stop) or nu_mu CC with the wrong track.
    # nu_tau CC are left out: tau -> mu has a real muon and there is no tau tag.
    tagged = [i for i in idx if c["n_muon_cand"][i] > 0
              and not (c["is_cc"][i] == 1 and abs(int(c["flavour_true"][i])) == 16)]
    if tagged:
        right = sum(1 for i in tagged if c["is_cc"][i] == 1
                    and abs(int(c["flavour_true"][i])) == 14 and c["muon_matched"][i] > 0)
        m["mu_purity_" + tag] = right / len(tagged)
    dth = [c["shw_hits_dtheta_mrad"][i] for i in idx if fin(c["shw_hits_dtheta_mrad"][i])]
    m["eff_shw_" + tag] = len(dth) / len(idx)
    m["shw_dtheta_q68_" + tag] = _quantile(dth, 0.68)
    # The muon is taken out of the shower: only where it is the true one, or
    # where there is neither a true muon nor a candidate.
    mu_ok = [i for i in idx
             if c["muon_matched"][i] > 0
             or (not fin(c["p_mu_true"][i]) and c["n_muon_cand"][i] == 0)]
    dpt = [c["ptmiss_hits"][i] - c["ptmiss_true"][i] for i in mu_ok
           if fin(c["ptmiss_hits"][i]) and fin(c["ptmiss_true"][i])]
    m["ptmiss_s68_" + tag] = _sigma68(dpt)
    return m


def pfa_metrics(path: str, zrange: tuple[float, float] | None = None,
                fid: tuple[float, float] | None = None,
                si_pitch: float | None = None) -> dict[str, float]:
    """PFA metrics from a ShipPFA.root (job7_pfa_rntuple.py); `zrange`, `fid`
    and `si_pitch` as in pfa_metrics_from_columns.

    An absent file or RNTuple returns {} rather than raising, as track_metrics
    does: a chain without the PFA simply has no PFA metrics. The payload checks
    that an objective it needs is present.
    """
    import os

    if not os.path.isfile(path):
        return {}
    try:
        cols = read_columns(path, "EventPFA", _PFA_INT_COLS, _PFA_FLOAT_COLS)
    except Exception:  # noqa: BLE001 - an absent RNTuple is not an error here
        return {}
    for ints, floats in ((_PFA_OPT_INT_COLS, ()), ((), _PFA_OPT_FLOAT_COLS)):
        for name in ints + floats:
            try:
                cols.update(read_columns(
                    path, "EventPFA", (name,) if ints else (),
                    (name,) if floats else ()))
            except Exception:  # noqa: BLE001 - an older file without it
                continue
    return pfa_metrics_from_columns(cols, zrange, fid, si_pitch)
