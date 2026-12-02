#!/usr/bin/env python3
# MF6 INPUT MODIFICATIONS: Convert structured MF6 face flows for the existing PAR2 reader.
r"""Convert a regular, fully saturated MF6 flow field into PAR2's text input.

Required inputs are an MF6 binary budget (.cbb/.cbc/.bud) containing FLOW-JA-FACE
and its matching DIS binary grid (.dis.grb). NumPy and FloPy are required.

Example from csci596/project (activate an environment containing FloPy first)::

    python par2_project/Utilities/mf6_to_par2.py \
        --budget simulations/shared_logk_200x100/mc1/mf6_output/mf6_model.cbb \
        --grid simulations/shared_logk_200x100/mc1/mf6_output/mf6_model.dis.grb \
        --output simulations/shared_logk_200x100/mc1/mf6_output/par2_input.ftl

This writes PAR2's required QXX/QYY[/QZZ] blocks, NOT a general-purpose LMT6 file
for MT3DMS. Values remain volumetric face flows. PAR2 performs the area/porosity
conversion itself. Rows and layers retain MODFLOW ordering, matching the legacy
MF2005 import path: do not flip y/z signs or reverse rows/layers a second time.

Restrictions: fully saturated, uniform axis-aligned DIS cells, flat top, equal
layer thicknesses, and no inactive/pass-through cells. Saturation is assumed,
not inferred from heads: unconfined/partially saturated models are unsupported.
Boundary-package fluxes are not invented as extra faces; reconstructed face
flows use the same closed external-face convention as the existing PAR2 reader.
One saved flow field is selected (last by default), because PAR2 loads its flow
field once at startup. Continuous particle sources do not make the flow transient.

References:
https://flopy.readthedocs.io/en/latest/source/flopy.mf6.utils.postprocessing.html
https://water.usgs.gov/ogw/modflow/mf6io_6.0.4.pdf
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import tempfile


# MF6 INPUT MODIFICATIONS: Keep --help available without importing scientific packages.
def _numpy():
    try:
        import numpy as np
    except ImportError as error:
        raise RuntimeError("NumPy is required") from error
    return np


# MF6 INPUT MODIFICATIONS: Validate geometry against PAR2's single dx/dy/dz grid.
def validate_grid(grid):
    """Return the PAR2 grid block, or reject geometry the current reader cannot use."""
    np = _numpy()
    if grid.grid_type.upper() != "DIS":
        raise ValueError("Only regular structured DIS grids are supported.")
    nlay, nrow, ncol = (int(value) for value in grid.shape)
    if min(nlay, nrow, ncol) <= 0:
        raise ValueError("Grid dimensions must be positive.")
    if not np.all(np.asarray(grid.idomain) == 1):
        raise ValueError("Inactive or vertical pass-through cells are unsupported by PAR2's current grid.")
    if not np.isfinite(grid.angrot) or not np.isclose(grid.angrot, 0.0, atol=1e-12, rtol=0):
        raise ValueError("Rotated grids are unsupported; use an axis-aligned grid.")

    def uniform_positive(values, name):
        values = np.asarray(values, dtype=float)
        if values.size == 0 or not np.all(np.isfinite(values)) or np.any(values <= 0):
            raise ValueError(name + " must be finite and positive.")
        if not np.allclose(values, values.flat[0], rtol=1e-9, atol=1e-12):
            raise ValueError(name + " must be uniform for the current PAR2 grid.")
        return float(values.flat[0])

    dx = uniform_positive(grid.delr, "Column width dx")
    dy = uniform_positive(grid.delc, "Row width dy")
    top = np.asarray(grid.top, dtype=float).reshape(nrow, ncol)
    bottom = np.asarray(grid.bot, dtype=float).reshape(nlay, nrow, ncol)
    if not np.all(np.isfinite(top)) or not np.all(np.isfinite(bottom)):
        raise ValueError("Grid elevations must be finite.")
    if not np.allclose(top, top.flat[0], rtol=0, atol=1e-9):
        raise ValueError("A flat model top is required by the current PAR2 grid.")
    upper = np.concatenate((top[None, :, :], bottom[:-1]), axis=0)
    dz = uniform_positive(upper - bottom, "Layer thickness dz")
    return {"dimension": [ncol, nrow, nlay], "cell size": [dx, dy, dz]}


# MF6 INPUT MODIFICATIONS: Write full-precision, C-ordered volumetric face-flow blocks.
def write_par2_faceflows(output_file, right, front, lower, *, overwrite=False):
    """Write the subset of formatted FTL understood by FaceField.cuh.

    Arrays have shape (layer, row, column). A one-layer model omits QZZ because
    PAR2 does not read vertical face flows when nz == 1. Never divide by porosity
    or face area here. The output is published atomically; inputs are not changed.
    """
    np = _numpy()
    arrays = [np.asarray(values, dtype=np.float64) for values in (right, front, lower)]
    shape = arrays[0].shape
    if len(shape) != 3 or min(shape) <= 0 or any(array.shape != shape for array in arrays):
        raise ValueError("Face-flow arrays must share a nonempty (layer, row, column) shape.")
    if any(not np.all(np.isfinite(array)) for array in arrays):
        raise ValueError("Face flows contain nonfinite values.")
    output = Path(output_file).expanduser()
    if output.exists() and not overwrite:
        raise FileExistsError(f"Output already exists: {output}. Use --overwrite to replace it.")
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="ascii", newline="\n",
                                         dir=output.parent, prefix=output.name + ".", suffix=".tmp",
                                         delete=False) as stream:
            temporary = Path(stream.name)
            stream.write("# PAR2 face-flow input converted from MF6; volumetric flows, not velocities.\n")
            stream.write("# PAR2-specific Q blocks; not a complete MT3DMS/LMT6 transport-link file.\n")
            labels = ("QXX", "QYY", "QZZ") if shape[0] > 1 else ("QXX", "QYY")
            for label, array in zip(labels, arrays):
                # The leading space and quote match PAR2's literal prefix search.
                stream.write(f" '{label:<16}'\n")
                np.savetxt(stream, array.reshape(-1, shape[2]), fmt="%.17e")
        if overwrite:
            os.replace(temporary, output)
        else:
            # An exclusive atomic link prevents a concurrent writer being overwritten.
            os.link(temporary, output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return output


# MF6 INPUT MODIFICATIONS: Extract a single MF6 field using FloPy's documented sign mapping.
def convert_mf6_to_par2(budget_file, grid_file, output_file, *, time_index=-1, overwrite=False):
    """Convert one saved MF6 flow field; return paths, time, grid settings, and flow ranges.

    time_index is zero-based in saved budget times; -1 selects the last. The
    returned 'grid' dictionary can be used directly in a PAR2 YAML config.
    The same fully saturated geometry/units must be used by PAR2.
    """
    np = _numpy()
    try:
        from flopy.mf6.utils import MfGrdFile
        from flopy.mf6.utils.postprocessing import get_structured_faceflows
        from flopy.utils import CellBudgetFile
    except ImportError as error:
        raise RuntimeError("FloPy is required") from error
    budget_path, grid_path = (Path(value).expanduser().resolve() for value in (budget_file, grid_file))
    output = Path(output_file).expanduser().resolve()
    for path in (budget_path, grid_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    if output in (budget_path, grid_path):
        raise ValueError("The output path must not replace either MF6 input file.")
    if output.exists() and not overwrite:
        raise FileExistsError(f"Output already exists: {output}. Use --overwrite to replace it.")
    binary_grid = MfGrdFile(grid_path, verbose=False)
    par2_grid = validate_grid(binary_grid)
    with CellBudgetFile(budget_path, precision="double") as budget:
        steps = budget.get_kstpkper()
        times = budget.get_times()
        if not steps or len(steps) != len(times):
            raise ValueError("Budget has no usable saved timestep information.")
        if not -len(steps) <= time_index < len(steps):
            raise ValueError(f"time_index {time_index} is outside the {len(steps)} saved flow fields.")
        index = time_index % len(steps)
        kstp, kper = (int(value) for value in steps[index])
        names = {name.strip().upper() for name in budget.get_unique_record_names(decode=True)}
        if "FLOW-JA-FACE" not in names:
            raise ValueError("Budget contains no FLOW-JA-FACE. Enable flow saving and BUDGET output in MF6.")
        records = budget.get_data(text="FLOW-JA-FACE", kstpkper=(kstp, kper))
        if len(records) != 1:
            raise ValueError("Expected exactly one FLOW-JA-FACE record for the selected model/time.")
        flowja = np.asarray(records[0])
        if flowja.size != binary_grid.nja or not np.all(np.isfinite(flowja)):
            raise ValueError("Budget connectivity does not match the grid, or flows are nonfinite.")
        # FloPy returns the legacy right/front/lower face convention, not DATA-SPDIS.
        flows = get_structured_faceflows(flowja, grb_file=grid_path)
        total_time = float(times[index])
    write_par2_faceflows(output, *flows, overwrite=overwrite)
    return {
        "output": str(output), "budget": str(budget_path), "binary_grid": str(grid_path),
        "saved_time_index": index, "kstp": kstp + 1, "kper": kper + 1, "totim": total_time,
        "grid": par2_grid, "fully_saturated_assumed": True,
        "flow_units": "model length^3 / model time; PAR2 divides by area and porosity",
        "coordinate_convention": "x=column index, y=row index, z=layer index, as in PAR2's MF2005 reader",
        "face_flow_ranges": {
            name: {"min": float(array.min()), "max": float(array.max())}
            for name, array in zip(("QXX", "QYY", "QZZ"), flows)
            if name != "QZZ" or binary_grid.nlay > 1
        },
    }


# MF6 INPUT MODIFICATIONS: Provide command-line use without changing the notebook or PAR2.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--budget", required=True, type=Path, help="MF6 binary cell-budget file")
    parser.add_argument("--grid", required=True, type=Path, help="Matching structured DIS binary grid (.dis.grb)")
    parser.add_argument("--output", required=True, type=Path, help="PAR2 text flow input (.ftl)")
    parser.add_argument("--time-index", type=int, default=-1, help="Saved flow field index, zero-based; default: last")
    parser.add_argument("--overwrite", action="store_true", help="Explicitly replace an existing output")
    arguments = parser.parse_args(argv)
    try:
        report = convert_mf6_to_par2(arguments.budget, arguments.grid, arguments.output,
                                    time_index=arguments.time_index, overwrite=arguments.overwrite)
    except (OSError, ValueError, RuntimeError, IndexError) as error:
        parser.exit(1, f"Conversion failed: {error}\n")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
