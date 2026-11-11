"""The geometry bridge: derived limits and the feasibility gate.

The claim under test is that the search box is feasible *by construction* up to
one honest constraint: the longitudinal budget the two silicon detectors share
(SiTarget + SiTarget_SiPad_gap + SiPad <= SiDetector_total_dim_z, fixed layout
of 2026-10-23). No point of the box may be refused for any other reason. That is
what `SiTarget_XY_plane_gap_frac` buys: a fraction of a budget the template
derives, so the whole [0, 1] interval is legal whatever the layer's air is.
Everything here is checked against `config.py` itself rather than against a copy
of its formulas, so a change to `SND_compact_template.xml` shows up as a failure
here instead of as a run full of INFEASIBLE trials.

No ROOT and no key4hep needed: `config.py` and `parse_geometry.py` are pure
python, which is what makes this gate cheap enough to run per trial.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest
import yaml

from mobo.core.search_space import SearchSpace
from mobo.ship.geometry import Geometry

# The experiment's own search space, read from its config so the two cannot drift.
SPACE_FILE = Path(__file__).resolve().parents[2] / "conf" / "experiment" / "snd_proxy.yaml"
SPACE = yaml.safe_load(SPACE_FILE.read_text())
# What config.py says when the layers do not fit the longitudinal budget: the one
# legitimate reason for the gate to refuse a point of the box.
OVER_BUDGET = "presupuesto longitudinal excedido"


@pytest.fixture(scope="module")
def geometry() -> Geometry:
    return Geometry()


@pytest.fixture(scope="module")
def space() -> SearchSpace:
    return SearchSpace.from_config(SPACE)


# ── the baseline ─────────────────────────────────────────────────────────────


def test_baseline_is_inside_the_search_box(geometry, space):
    """Trial 0 is the baseline, so the baseline must be a point of the cube."""
    params = geometry.baseline_params()
    unit = space.to_unit(params)
    for spec, u in zip(space.specs, unit, strict=False):
        assert 0.0 <= u <= 1.0, (
            f"{spec.name} = {params[spec.name]} is outside [{spec.low}, {spec.high}]"
        )
        # And not *at* a clipped edge by accident: to_unit clamps, so a value
        # outside the range would silently look like a corner.
        assert spec.low <= float(params[spec.name]) <= spec.high


def test_baseline_params_reproduce_the_baseline_constants(geometry):
    """Trial 0 must be the baseline exactly, not approximately.

    A round trip through the search space is now the identity — every parameter
    is a template constant — so this is cheap to assert and there is no longer
    any inversion that could drift. Still compared as *rendered*, since that is
    what actually reaches the XML.
    """
    constants = geometry.constants_for(geometry.baseline_params())
    assert set(constants) == set(geometry.base_constants)
    for key, value in constants.items():
        assert geometry.config.format_value(key, value) == geometry.config.format_value(
            key, geometry.base_constants[key]
        ), key


def test_regression_baseline_xml_is_unchanged(geometry, tmp_path):
    """Rendering through the optimizer must equal rendering the old way.

    The old way is `make_variants.py` / `config.py`: base constants straight
    from parameters_template.yaml. Same output directory in both cases, since
    the include refs are rewritten relative to it.
    """
    direct = tmp_path / "direct.xml"
    ok, _lines, errors = geometry.config.write_variant(
        dict(geometry.base_constants), direct
    )
    assert ok, errors

    through_search_space = tmp_path / "reparametrized.xml"
    ok, _lines, errors = geometry.write(
        geometry.constants_for(geometry.baseline_params()), through_search_space
    )
    assert ok, errors

    assert direct.read_text() == through_search_space.read_text()


# ── derived limits vs the real renderer ──────────────────────────────────────


VARIANTS = [
    ("baseline", {}),
    ("thin_sitarget_W", {"SiTarget_WThickness": 2.0}),
    # (both start from fewer layers: 120 of them would not fit with 8 mm of W or
    # 15 mm of air, and each variant has to be a feasible point to probe from)
    ("thick_sitarget_W", {"SiTarget_WThickness": 8.0, "SiTarget_NLayers": 100}),
    ("thick_sipad_W", {"SiPad_WThickness": 30.0}),
    ("few_sitarget_layers", {"SiTarget_NLayers": 20}),
    ("airy_layers", {"SiTarget_layer_slack": 15.0, "SiPad_layer_gap": 10.0, "SiTarget_NLayers": 70}),
]


@pytest.mark.parametrize("name,overrides", VARIANTS, ids=[v[0] for v in VARIANTS])
def test_limits_are_exactly_the_boundary_of_feasibility(geometry, name, overrides):
    """N_max must build and N_max + 1 must not. That is what "max" has to mean.

    Each count is bounded by the budget the other detector leaves at the point
    asked for, so each is probed with the other held where it is.
    """
    params = dict(geometry.base_constants, **overrides)
    assert geometry.check_constants(params) is None, f"{name}: the variant itself must build"
    limits = geometry.limits(params)
    assert limits.sipad_nlayers_max >= 1
    assert limits.sitarget_nlayers_max >= 1

    at_target_max = dict(params, SiTarget_NLayers=limits.sitarget_nlayers_max)
    assert geometry.check_constants(at_target_max) is None, (
        f"{name}: the SiTarget limit is itself infeasible"
    )
    over = dict(params, SiTarget_NLayers=limits.sitarget_nlayers_max + 1)
    assert OVER_BUDGET in (geometry.check_constants(over) or ""), (
        f"{name}: SiTarget limit is too low"
    )

    at_pad_max = dict(params, SiPad_NLayers=limits.sipad_nlayers_max)
    assert geometry.check_constants(at_pad_max) is None, (
        f"{name}: the SiPad limit is itself infeasible"
    )
    over = dict(params, SiPad_NLayers=limits.sipad_nlayers_max + 1)
    assert OVER_BUDGET in (geometry.check_constants(over) or ""), (
        f"{name}: SiPad limit is too low"
    )

    # -- the XY gap: the fraction *is* the bound, 1 must build and land exactly
    # on the maximum, anything past it must not. Read back off the rendered
    # geometry, so the template stays the only place that owns the arithmetic.
    at_gap = dict(params, SiTarget_XY_plane_gap_frac=1.0)
    assert geometry.check_constants(at_gap) is None, (
        f"{name}: the XY gap limit is itself infeasible"
    )
    resolved = geometry.resolve(at_gap)
    assert resolved["SiTarget_XY_plane_gap"] == resolved["SiTarget_XY_plane_gap_max"], (
        f"{name}: frac = 1 must land exactly on the maximum, not near it"
    )
    over_gap = dict(params, SiTarget_XY_plane_gap_frac=1.01)
    assert geometry.check_constants(over_gap) is not None, (
        f"{name}: a fraction above 1 must be rejected"
    )


@pytest.mark.parametrize("name,overrides", VARIANTS, ids=[v[0] for v in VARIANTS])
def test_a_limit_leaves_less_than_one_layer_of_budget(geometry, name, overrides):
    """At N_max the budget is used up to less than one more layer, read off the
    resolved geometry -- the limit is tight, not merely safe."""
    params = dict(geometry.base_constants, **overrides)
    limits = geometry.limits(params)
    c = geometry.resolve(dict(params, SiTarget_NLayers=limits.sitarget_nlayers_max))
    left = c["SiDetector_total_dim_z"] - (
        c["SiTarget_dim_z"] + c["SiTarget_SiPad_gap"] + c["SiPad_dim_z"]
    )
    assert 0 <= left + geometry.config.OVERLAP_TOL
    assert left < c["SiTarget_LayerThickness"], name


def test_the_coupling_between_the_two_detectors_is_respected(geometry):
    """The two silicon detectors share one budget: a longer SiPad leaves room for
    fewer SiTarget layers, and thicker SiTarget layers for fewer SiPad ones."""
    base = geometry.base_constants
    few = geometry.limits(dict(base, SiPad_NLayers=4))
    many = geometry.limits(dict(base, SiPad_NLayers=22, SiPad_WThickness=30.0))
    assert few.sitarget_nlayers_max > many.sitarget_nlayers_max

    thin = geometry.limits(dict(base, SiTarget_WThickness=2.0))
    thick = geometry.limits(dict(base, SiTarget_WThickness=8.0))
    assert thin.sipad_nlayers_max > thick.sipad_nlayers_max


# ── the cube is feasible by construction ─────────────────────────────────────


def test_every_feasible_corner_of_the_cube_builds(geometry, space):
    """The extremes are where a bad parametrization breaks.

    Not every corner is meant to build: "120 thick, airy SiTarget layers and 22
    thick SiPad ones" does not fit 2200 mm, and the gate is supposed to say so.
    What is tested is the implication -- a rejection can only ever come from the
    budget, never from the parametrization mangling a feasible point. Measured
    on 2026-10-26: 94 of the 128 corners build.
    """
    import itertools

    built = 0
    for corner in itertools.product([0.0, 1.0], repeat=space.dim):
        params = space.to_params(corner)
        reason = geometry.check(params)
        if reason is None:
            built += 1
        else:
            # Anything but the budget means the parametrization produced a
            # nonsensical geometry, which is the bug this test exists to catch.
            assert OVER_BUDGET in reason, f"corner {corner} rejected for: {reason}"
    assert built >= 2 ** (space.dim - 1), (
        f"only {built}/{2**space.dim} corners build; the box is mostly empty"
    )


def test_most_of_the_cube_builds(geometry, space):
    """The interior has to be usable, not merely non-crashing.

    The only geometries the gate may refuse are the ones that do not fit; if
    that were most of the cube the optimizer would spend its budget discovering
    the parametrization instead of the physics. Two thirds is a floor, not a
    target -- the measured figure at the ranges of snd_proxy is about 85 %.
    """
    import random

    rng = random.Random(20260801)
    ok = 0
    trials = 60
    for _ in range(trials):
        params = space.to_params([rng.random() for _ in range(space.dim)])
        reason = geometry.check(params)
        if reason is None:
            ok += 1
        else:
            assert OVER_BUDGET in reason, (
                f"rejected for something other than not fitting: {reason}"
            )
    assert ok >= 2 * trials // 3, f"only {ok}/{trials} of the cube builds"


def test_the_xy_gap_lands_inside_its_limit(geometry, space):
    """Anywhere in the box, the derived gap stays a legal slice within budget.

    Read off the *rendered* geometry: the fraction is what this layer passes on,
    and the whole claim is that the template turns it into a length that is both
    positive (Geant4 rejects a slice of null extent) and no larger than the
    budget it is a fraction of.
    """
    import random

    rng = random.Random(7)
    for _ in range(40):
        params = space.to_params([rng.random() for _ in range(space.dim)])
        resolved = geometry.resolve(geometry.constants_for(params))
        gap, gap_max = (
            resolved["SiTarget_XY_plane_gap"],
            resolved["SiTarget_XY_plane_gap_max"],
        )
        assert 0 < gap <= gap_max


# ── the gate rejects what it should ──────────────────────────────────────────


def test_infeasible_geometry_is_rejected_without_raising(geometry):
    """The classic mistake: thicken the absorbers and keep the layer counts.

    120 SiTarget layers of 8 mm W and 22 SiPad layers of 30 mm W are about
    1860 + 780 mm, over the 2200 mm the two share; the gate says so instead of
    raising.
    """
    bad = dict(
        geometry.base_constants,
        SiTarget_NLayers=120,
        SiTarget_WThickness=8.0,
        SiPad_NLayers=22,
        SiPad_WThickness=30.0,
    )
    reason = geometry.check_constants(bad)
    assert reason is not None
    assert OVER_BUDGET in reason


def test_touching_envelopes_are_not_an_overlap(geometry):
    """SiTarget, the 10 mm gap and SiPad are chained exactly -- by construction.

    Their z values come out of different expressions that are algebraically
    equal, so for a thickness that is not a round number they differ in the last
    bits. A strict inequality in the overlap and gap checks turns that into a
    spurious rejection, which an optimizer proposing arbitrary floats hits
    constantly (config.OVERLAP_TOL exists for this).
    """
    awkward = dict(geometry.base_constants, SiPad_WThickness=10.123456789123)
    limits = geometry.limits(awkward)
    constants = dict(awkward, SiTarget_NLayers=limits.sitarget_nlayers_max)
    assert geometry.check_constants(constants) is None

    # The tolerance that makes this work must stay far below anything physical,
    # so it can never hide a real overlap: 1 nm against detectors of 100s of mm.
    assert 0 < geometry.config.OVERLAP_TOL <= 1e-6


def test_unknown_parameter_names_are_a_hard_error(geometry):
    with pytest.raises(RuntimeError, match="not a template constant"):
        geometry.constants_for({"SiPad_WThicknes": 10})  # typo


def test_check_reports_the_reason_rather_than_raising(geometry):
    """A SiTarget far longer than the budget: a reason back, not an exception."""
    reason = geometry.check_constants(dict(geometry.base_constants, SiTarget_NLayers=500))
    assert reason is not None and reason


# ── the boundary of the box, where the acquisition likes to sit ──────────────


def test_the_xy_gap_pinned_at_its_maximum_always_builds(geometry, space):
    """Boundaries are exactly where `optimize_acqf` puts its candidates, so a
    limit that is only reachable in theory is not a limit — it is a third of the
    budget spent on INFEASIBLE trials.

    This caught a real one, back when this layer turned the fraction into a
    length itself: the gap is compared against its own derived maximum inside
    the template, and rendering it through `format_value`'s six significant
    digits rounded it *up* past that maximum for about a third of parameter
    combinations. The interpolation lives in the template now and the fraction
    is written at full precision, so the failure mode is gone by construction —
    this test is what keeps it that way.

    Only the geometries that fit are asserted on: a fraction of 1.0 cannot
    rescue a layer count the envelope was never going to hold.
    """
    index = space.names.index("SiTarget_XY_plane_gap_frac")
    rng = random.Random(90210)
    checked = 0
    for _ in range(40):
        unit = [rng.random() for _ in range(space.dim)]
        unit[index] = 1.0
        params = space.to_params(unit)
        limits = geometry.limits(params)
        constants = geometry.constants_for(params)
        if (
            constants["SiPad_NLayers"] > limits.sipad_nlayers_max
            or constants["SiTarget_NLayers"] > limits.sitarget_nlayers_max
        ):
            continue
        assert geometry.check(params) is None, (
            f"SiTarget_XY_plane_gap_frac=1.0 rejected: {geometry.check(params)}"
        )
        checked += 1
    assert checked, "no feasible sample to check the gap maximum on"


def test_the_gap_at_its_maximum_survives_rendering(geometry):
    """The rendered XML must resolve to a gap that is <= the resolved maximum.

    Checked against the parser rather than against our own arithmetic, since
    the failure mode was precisely a disagreement between the two.
    """
    rng = random.Random(7)
    for _ in range(25):
        params = dict(
            geometry.base_constants,
            SiTarget_NLayers=rng.randint(20, 120),
            SiTarget_WThickness=rng.uniform(2.0, 8.0),
            SiTarget_layer_slack=rng.uniform(1.0, 15.0),
        )
        constants = geometry.constants_for(dict(params, SiTarget_XY_plane_gap_frac=1.0))
        resolved = geometry.resolve(constants)
        assert resolved["SiTarget_XY_plane_gap"] <= resolved["SiTarget_XY_plane_gap_max"]
