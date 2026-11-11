"""Bridge to the existing DD4hep variant machinery, and the derived limits.

Two jobs.

**1. Knowing what fits.** The layout is fixed (2026-10-23): every detector is
chained from z = 0, each one's length is `NLayers x LayerThickness`, and the gaps
inside a layer are lengths, not `auto`. What bounds a layer count is therefore
the LONGITUDINAL BUDGET the two silicon detectors share
(`config.BUDGET`: SiTarget_dim_z + SiPad_dim_z + SiTarget_SiPad_gap <=
SiDetector_total_dim_z), and a count is bounded by the other detector's length
at the point asked for. Every search parameter is a template constant, passed
straight through; the one derived budget -- where the Y plane sits in the air of
a SiTarget layer -- is a fraction in the template itself
(`SiTarget_XY_plane_gap_frac`), so this module never has to know its formula.

**2. Not duplicating the template.** The limits are computed from the resolved
`<define>` block (layer thicknesses, the other detector's length) with the very
parser the rest of the project uses, and the budget's terms are read from
`config.BUDGET` -- not copied here. `tests/ship/test_geometry.py` pins them
against the real renderer: N_max builds, N_max + 1 does not.

`config.write_variant(..., dry_run=True)` is then the final gate: cheap, exact,
and it costs no CPU to reject a geometry that would not have built.
"""

from __future__ import annotations

import importlib.util
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..paths import repo_root  # re-exported: the ship layer's callers expect it here


def geometry_dir() -> Path:
    return repo_root() / "Optimization" / "Simulation" / "geometry"


def load_module(name: str, path: Path) -> Any:
    """Import a file by path, exactly as `controller.py` does and for the reason.

    `config` and `make_variants` are generic module names, and key4hep's
    PYTHONPATH is crowded enough that a plain import can pick up something else
    entirely.
    """
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


# NOTE: there is deliberately no table of derived parameters here: every search
# parameter is a template constant and `constants_for` is a pass-through.


@dataclass(frozen=True)
class Limits:
    """The derived upper bounds: what fits, and what the XY fraction is *of*."""

    sipad_nlayers_max: int
    sitarget_nlayers_max: int
    sitarget_xy_gap_max: float

    def as_dict(self) -> dict[str, float]:
        return {
            "SiPad_NLayers_max": float(self.sipad_nlayers_max),
            "SiTarget_NLayers_max": float(self.sitarget_nlayers_max),
            "SiTarget_XY_plane_gap_max": self.sitarget_xy_gap_max,
        }


class Geometry:
    """Renders and validates SND variants, and knows their derived limits."""

    def __init__(
        self,
        geo_dir: str | Path | None = None,
        params_file: str | Path | None = None,
        template: str | Path | None = None,
    ) -> None:
        self.geo_dir = Path(geo_dir) if geo_dir else geometry_dir()
        self.config = load_module("mobo_geo_config", self.geo_dir / "config.py")
        self.template = Path(template) if template else Path(self.config.TEMPLATE)
        self.params_file = Path(params_file) if params_file else Path(self.config.PARAMS)
        self.base_name, self.base_constants = self.config.load_params(self.params_file)

    # ── resolving the template ───────────────────────────────────────────────

    @property
    def _template_text(self) -> str:
        return self.template.read_text()

    def resolve(self, constants: dict[str, Any]) -> dict[str, float]:
        """Every `<define>` constant of the rendered template, evaluated.

        Pure python (xml.etree + the project's own resolver), so this works
        without ROOT and costs milliseconds — cheap enough to call per trial.
        """
        text = self.config.render(self._template_text, constants, self.geo_dir)
        return self.config._resolve_constants(text, self.geo_dir)

    def limits(self, params: dict[str, Any]) -> Limits:
        """Derived bounds for a set of *direct* parameters.

        Each layer count is bounded by the budget the other detector leaves at
        the point asked for: floor((cap - gap - other detector) / layer pitch).
        The XY gap maximum is resolved at the counts actually asked for (the
        template defines it from the layer's air).
        """
        c = self.resolve(self.direct_constants(params))
        cap_name, (target_key, pad_key, gap_key) = self.config.BUDGET
        room = c[cap_name] - c[gap_key] + self.config.OVERLAP_TOL
        pad_slack = c.get("SiPad_env_slack", 0.0)

        def fit(available: float, pitch: float) -> int:
            return int(math.floor(available / pitch)) if pitch > 0 else 0

        return Limits(
            sipad_nlayers_max=max(
                0, fit(room - c[target_key] - pad_slack, c["SiPad_LayerThickness"])
            ),
            sitarget_nlayers_max=max(
                0, fit(room - c[pad_key], c["SiTarget_LayerThickness"])
            ),
            sitarget_xy_gap_max=float(c["SiTarget_XY_plane_gap_max"]),
        )

    # ── parameters -> constants ──────────────────────────────────────────────

    def direct_constants(self, params: dict[str, Any]) -> dict[str, Any]:
        """Base constants overridden by the parameters that *are* constants."""
        constants = dict(self.base_constants)
        unknown = [k for k in params if k not in constants]
        if unknown:
            # Same typo guard as make_variants.py: a parameter that matches
            # nothing is a bug in the config, not something to ignore.
            raise RuntimeError(
                "parameter(s) that are not a template constant: "
                + ", ".join(sorted(unknown))
            )
        for key, value in params.items():
            if key in constants:
                constants[key] = value
        return constants

    def constants_for(self, params: dict[str, Any]) -> dict[str, Any]:
        """Search-space parameters -> the full constants dict `config.py` wants.

        A pass-through, and that is the point: every search parameter is a
        template constant, including `SiTarget_XY_plane_gap_frac`, so nothing
        here can disagree with the template about what a parameter means.
        """
        return self.direct_constants(params)

    def baseline_params(self) -> dict[str, Any]:
        """The template's own design, expressed in search-space coordinates.

        The identity: every search parameter is a template constant, so there
        is nothing to invert -- the strongest form the "trial 0 reproduces the
        baseline" claim can take.
        """
        return dict(self.base_constants)

    # ── the gate ─────────────────────────────────────────────────────────────

    def check(self, params: dict[str, Any]) -> str | None:
        """Would this geometry build? None if yes, the reason if not.

        A dry run of the real renderer: identical validation, nothing written.
        """
        try:
            constants = self.constants_for(params)
        except RuntimeError as exc:
            return str(exc)
        return self.check_constants(constants)

    def check_constants(self, constants: dict[str, Any]) -> str | None:
        try:
            ok, _lines, errors = self.config.write_variant(
                constants, self.geo_dir / "variants" / "_gate.xml", dry_run=True
            )
        except RuntimeError as exc:
            # Raised before validation even runs: an unsizable `auto`, an
            # unresolved placeholder. Same outcome, so report it the same way.
            return str(exc)
        return None if ok else "; ".join(errors)

    def write(
        self, constants: dict[str, Any], out_path: str | Path
    ) -> tuple[bool, list[str], list[str]]:
        """Render and write one compact file. Returns (ok, summary, errors)."""
        return self.config.write_variant(constants, Path(out_path), dry_run=False)
