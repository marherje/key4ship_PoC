"""The SND-PFA metrics, against values worked out by hand.

Twenty events, written out so every metric can be counted on one's fingers:

  * 10 nu_mu CC: the muon is identified in 6 of them;
    E_nu,true = 10 GeV and E_nu,reco = 5, 6, ..., 14 GeV;
  * 5 NC: one of them has a (fake) muon candidate;
  * 5 nu_e CC: none has a candidate; 4 have a primary-electron cluster, at
    10, 20, 30, 40 mrad from the true electron.

The definitions are tested without ROOT (pfa_metrics_from_columns), and the
reading of a real EventPFA RNTuple with it (marked key4hep).

    pytest tests/ship/test_pfa_metrics.py
"""

from __future__ import annotations

import gc

import pytest

from mobo.ship.metrics import pfa_metrics, pfa_metrics_from_columns

KEYS = {
    "eff_muon_id", "fake_muon_nc", "res_pmu", "bias_ehad", "res_ehad",
    "res_enu", "frac_leak_mtc", "nevents_pfa", "dpmu_q68", "dtheta_e_q68",
    "eff_e_cluster",
}


def rows() -> list[dict[str, float]]:
    out = []
    for i in range(10):                       # nu_mu CC
        out.append({
            "flavour_true": 14, "is_cc": 1,
            "n_muon_cand": 1 if i < 6 else 0, "muon_matched": 1 if i < 6 else 0,
            "E_nu_true": 10.0, "E_nu_reco": 5.0 + i,
            "E_had_true": 4.0, "E_had_reco": 3.0,
            # 4 of the 15 nu_mu CC + NC events have > 30 % of E_had in the MTC
            "E_had_reco_mtc": 2.0 if i < 4 else 0.5,
            "p_mu_true": 10.0, "p_mu_reco": 8.0 + i if i < 6 else 0.0,
            "e_cluster_found": 0, "e_dtheta_mrad": float("nan"),
        })
    for i in range(5):                        # NC
        out.append({
            "flavour_true": 14, "is_cc": 0,
            "n_muon_cand": 1 if i == 0 else 0, "muon_matched": 0,
            "E_nu_true": 10.0, "E_nu_reco": 3.0,
            "E_had_true": 4.0, "E_had_reco": 3.0, "E_had_reco_mtc": 0.5,
            "p_mu_true": float("nan"), "p_mu_reco": 0.0,
            "e_cluster_found": 0, "e_dtheta_mrad": float("nan"),
        })
    for i in range(5):                        # nu_e CC
        out.append({
            "flavour_true": 12, "is_cc": 1, "n_muon_cand": 0, "muon_matched": 0,
            "E_nu_true": 10.0, "E_nu_reco": 6.0,
            "E_had_true": 4.0, "E_had_reco": 3.0, "E_had_reco_mtc": 0.5,
            "p_mu_true": float("nan"), "p_mu_reco": 0.0,
            "e_cluster_found": 1 if i < 4 else 0,
            "e_dtheta_mrad": 10.0 * (i + 1) if i < 4 else float("nan"),
        })
    return out


def columns() -> dict[str, list[float]]:
    rs = rows()
    return {k: [float(r[k]) for r in rs] for k in rs[0]}


def check(m: dict[str, float]) -> None:
    assert KEYS <= set(m)
    assert m["nevents_pfa"] == 20
    # 6 of 10 nu_mu CC muons identified; 1 of 5 NC with a candidate.
    assert m["eff_muon_id"] == pytest.approx(0.6)
    assert m["fake_muon_nc"] == pytest.approx(0.2)
    assert m["fake_muon_nue"] == pytest.approx(0.0)
    # E_nu ratios 0.5 ... 1.4 on nu_mu CC: median (0.9 + 1.0) / 2 = 0.95, and
    # sigma68 = (s[int(0.84*9)] - s[int(0.16*9)]) / 2 = (1.2 - 0.6) / 2 = 0.3.
    assert m["bias_enu"] == pytest.approx(-0.05, abs=1e-6)
    assert m["res_enu"] == pytest.approx(0.3, abs=1e-6)
    # E_had 3 / 4 everywhere: bias -0.25 and no spread. nu_e CC are not in it.
    assert m["bias_ehad"] == pytest.approx(-0.25)
    assert m["res_ehad"] == pytest.approx(0.0)
    # 4 of the 15 nu_mu CC + NC events: 2 / 3 of E_had in the MTC.
    assert m["frac_leak_mtc"] == pytest.approx(4 / 15)
    # p_mu: (8 ... 13 - 10) / 10 = -0.2 ... 0.3 on the 6 found muons;
    # sigma68 = (s[int(0.84*5)] - s[int(0.16*5)]) / 2 = (0.2 - (-0.2)) / 2.
    assert m["res_pmu"] == pytest.approx(0.2, abs=1e-6)
    # |dp| = 0.2 0.1 0 0.1 0.2 0.3 -> sorted, index int(0.68 * 5) = 3: 0.2.
    assert m["dpmu_q68"] == pytest.approx(0.2, abs=1e-6)
    # 4 of 5 nu_e CC with an electron cluster; angles 10..40, index
    # int(0.68 * 3) = 2: 30 mrad.
    assert m["eff_e_cluster"] == pytest.approx(0.8)
    assert m["dtheta_e_q68"] == pytest.approx(30.0)


def test_definitions_by_hand():
    check(pfa_metrics_from_columns(columns()))


def test_file_without_electron_columns():
    # A ShipPFA.root from before the electron-direction columns: every other
    # metric is still there, the electron ones are simply absent.
    cols = {k: v for k, v in columns().items()
            if k not in ("e_cluster_found", "e_dtheta_mrad")}
    m = pfa_metrics_from_columns(cols)
    assert "dtheta_e_q68" not in m and "eff_e_cluster" not in m
    assert m["eff_muon_id"] == pytest.approx(0.6)


# The SiTarget-vertex metrics: the 10 nu_mu CC events interact in the SiTarget
# (z = 100 mm, SiTarget 0..1320 mm), the 10 others downstream of it.
SI_DZ = [0.2, -0.5, 0.9, -2.0, 3.0, 4.5, -8.0, 20.0]      # events 0-7; 8, 9: no vertex
SI_DPT = [0.1, -0.3, 0.5, 0.2, -0.1, 1.0]                 # events 0-5: the muon is found


def si_columns() -> dict[str, list[float]]:
    c = columns()
    nan = float("nan")
    c["vtx_true_z"] = [100.0] * 10 + [2000.0] * 10
    c["vtx_source"] = [3.0] * 8 + [0.0] * 2 + [1.0] * 10
    c["vtx_reco_z"] = ([100.0 + d for d in SI_DZ] + [nan] * 2
                       + [2500.0] * 10)               # far off, and outside: not counted
    c["shw_hits_dtheta_mrad"] = [10.0 * (i + 1) for i in range(9)] + [nan] + [999.0] * 10
    c["ptmiss_true"] = [1.0] * 20
    c["ptmiss_hits"] = [1.0 + d for d in SI_DPT] + [5.0] * 4 + [9.0] * 10
    return c


def test_sitarget_vertex_metrics_by_hand():
    m = pfa_metrics_from_columns(si_columns(), zrange=(0.0, 1320.0))
    assert m["n_vtx_si"] == 10
    # 8 of 10 with a vertex; |dz| < 1 mm: 0.2, -0.5, 0.9; < 5 mm: also -2, 3, 4.5.
    assert m["vtx_found_si"] == pytest.approx(0.8)
    assert m["vtx_frac1mm_si"] == pytest.approx(0.3)
    assert m["vtx_frac5mm_si"] == pytest.approx(0.6)
    # sorted dz -8 -2 -0.5 0.2 0.9 3 4.5 20: (s[int(0.84*7)] - s[int(0.16*7)]) / 2
    # = (3 - (-2)) / 2.
    assert m["vtx_dz_s68_si"] == pytest.approx(2.5)
    # 9 of 10 shower angles 10..90 mrad: index int(0.68 * 8) = 5 -> 60 mrad.
    assert m["eff_shw_si"] == pytest.approx(0.9)
    assert m["shw_dtheta_q68_si"] == pytest.approx(60.0)
    # p_T,miss on the 6 events with the muon found (events 6-9 have a true muon
    # that was not found): sorted -0.3 -0.1 0.1 0.2 0.5 1.0, (0.5 - (-0.3)) / 2.
    assert m["ptmiss_s68_si"] == pytest.approx(0.4)
    # The 10 nu_mu CC are the SiTarget sample: half the events.
    assert m["frac_si"] == pytest.approx(0.5)
    # Event-level metrics on them alone: 6 of 10 muons, 4 of 10 leak to the MTC.
    assert m["nevents_pfa_si"] == 10
    assert m["eff_muon_id_si"] == pytest.approx(0.6)
    assert m["frac_leak_mtc_si"] == pytest.approx(0.4)
    assert "fake_muon_nc_si" not in m            # no NC in the SiTarget
    # Everything else is unchanged.
    check(m)


def test_fiducial_region_by_hand():
    # The 5 NC events move to z = 1400 mm: in the SiPad, inside the fiducial
    # region 0..1500 mm but not in the SiTarget. The 5 nu_e CC stay at 2000 (MTC).
    c = si_columns()
    for i in range(10, 15):
        c["vtx_true_z"][i] = 1400.0
    m = pfa_metrics_from_columns(c, zrange=(0.0, 1320.0), fid=(0.0, 1500.0))
    assert m["frac_fid"] == pytest.approx(15 / 20)
    assert m["nevents_pfa_fid"] == 15
    # The muon metrics on the 10 nu_mu CC (all fiducial): as before.
    assert m["eff_muon_id_fid"] == pytest.approx(0.6)
    assert m["dpmu_q68_fid"] == pytest.approx(0.2, abs=1e-6)
    assert m["fake_muon_nc_fid"] == pytest.approx(0.2)
    assert "fake_muon_nue_fid" not in m          # every nu_e CC is in the MTC
    # Vertex: 8 SiTarget events with one + the 5 NC (vtx_source 1, 1100 mm off).
    assert m["n_vtx_fid"] == 15
    assert m["vtx_found_fid"] == pytest.approx(13 / 15)
    assert m["vtx_frac1mm_fid"] == pytest.approx(3 / 15)
    # Shower: 10..90 mrad (9) and 999 (5 NC): 14 values, index int(0.68 * 13) = 8.
    assert m["shw_dtheta_q68_fid"] == pytest.approx(90.0)
    # The SiTarget-only ones do not change.
    assert m["shw_dtheta_q68_si"] == pytest.approx(60.0)
    assert m["n_vtx_si"] == 10


def test_sitarget_metrics_need_the_range_and_the_columns():
    assert "vtx_frac1mm_si" not in pfa_metrics_from_columns(si_columns())
    assert "vtx_frac1mm_si" not in pfa_metrics_from_columns(columns(), zrange=(0.0, 1320.0))


def test_missing_file_is_not_an_error(tmp_path):
    assert pfa_metrics(str(tmp_path / "ShipPFA.root")) == {}


@pytest.mark.key4hep
def test_reads_an_eventpfa_rntuple(tmp_path):
    ROOT = pytest.importorskip("ROOT")
    path = str(tmp_path / "ShipPFA.root")
    ints = ("flavour_true", "is_cc", "n_muon_cand", "muon_matched",
            "e_cluster_found")
    model = ROOT.RNTupleModel.Create()
    for name in rows()[0]:
        model.MakeField["std::int32_t" if name in ints else "float"](name)
    writer = ROOT.RNTupleWriter.Recreate(model, "EventPFA", path)
    for r in rows():
        entry = writer.CreateEntry()
        for name, value in r.items():
            entry[name] = int(value) if name in ints else value
        writer.Fill(entry)
        del entry
    # The writer flushes and closes the file when it goes.
    del writer
    gc.collect()

    check(pfa_metrics(path))
