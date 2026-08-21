# eikonal_solver

A small generic 2-D eikonal and ray package. It provides a C++17/OpenMP
fast-marching solver and finite-width ray backprojection through MATLAB and
Python interfaces.

The numerical kernels live in `src/` and do not depend on MATLAB. MATLAB
bindings and build support live separately in `matlab/`.

## Python installation

Python requires Python 3.9 or later, NumPy, normal Python build tooling, a C++17
compiler and OpenMP. MATLAB is not required for the Python package.

From the repository root:

```bash
python -m pip install .
```

For development:

```bash
python -m pip install -e .
```

## MATLAB build

MATLAB requires a configured C++ MEX compiler (`mex -setup C++`) with C++17
and OpenMP support.

From the repository root in MATLAB:

```matlab
addpath matlab
eikonal.buildMex
```

This builds:

- `+eikonal/eikonalField.<mexext>`
- `+eikonal/rayProject.<mexext>`

in the `matlab/+eikonal/` package directory.

## MATLAB interface

The eikonal interface is:

```matlab
t = eikonal.eikonalField(slowness, dx, centre, sources)
t = eikonal.eikonalField(slowness, dx, centre, sources, order)
```

where:

- `slowness` is an `nx`-by-`ny` nodal slowness field;
- `dx` is the uniform grid spacing;
- `centre = [cx cy]` is the physical coordinate of the grid centre;
- `sources` is an `nSources`-by-2 array `[sx sy]`;
- `order` is `1` or `2`, with second order used by default;
- `t` has size `nx`-by-`ny`-by-`nSources` (source-last).

The old `s0` argument has been removed. Local source initialisation is derived
from the nodal slowness field itself. For an off-grid source, slowness is
bilinearly interpolated to the source position and averaged with the relevant
neighbouring-node value over each short source-to-node segment.

Ray projection uses:

```matlab
projection = eikonal.rayProject( ...
    travelTimes, dx, centre, sources, receivers, residuals, ds)
```

where `travelTimes` has size `nx`-by-`ny`-by-`nSources`, `receivers` is
`nReceivers`-by-2, and `residuals` has size `nReceivers`-by-`nSources`.
For one source, MATLAB may display the travel-time array as two-dimensional
because the trailing singleton dimension is suppressed.

Sources and receivers are checked against the node-centred grid extent.
Invalid grid spacing, non-finite inputs and non-positive slowness are rejected.

### Fast-marching behaviour

Order 1 uses first-order upwind updates. Order 2 uses second-order updates where
the required causal accepted values are available and falls back to first order
near the source and where a second-order stencil is unavailable. Trial values
are never used as known stencil values.

Source nodes are fixed initial conditions. Off-grid source slowness is obtained
by bilinear interpolation of the nodal slowness field. Seed travel times use the
source-to-node distance multiplied by the average of source and node slowness.

### Ray-projector behaviour

`eikonal.rayProject` and `project_rays` implement a finite-width deposition
operator, not a single-pixel ray rasterisation. Each ray is traced from its
receiver towards its source in steps `ds` along the negative normalised
travel-time gradient. The established interior gradient interpolation is
retained; near an outer boundary, the derivative of bilinear interpolation is
used to avoid an out-of-bounds stencil. Tracing stops when both coordinate
differences from the source are less than `2*dx`, or reports an error if the ray
leaves the grid, has a zero/non-finite gradient, or exceeds the step limit.

For each accepted segment, nearby nodes receive

```text
residual * dx * 0.5 * (1 + cos(pi*d/(2*dx)))
```

for transverse distance `d <= 2*dx`; this is the established Hann footprint.
The local candidate footprint is the segment's clipped 3-by-3 node
neighbourhood. Contributions from all receiver/source pairs accumulate without
additional path-length or footprint normalisation. Parallel execution uses
thread-local fields followed by a fixed-order reduction, avoiding the data race
in the historical multi-source implementation.

## Data convention

Spatial fields are always **x-first**. This is a coordinate convention, not
MATLAB matrix row/column semantics:

- `field(ix, iy)` is the value at `x(ix), y(iy)`;
- spatial fields have size `nx`-by-`ny`;
- multi-source fields are source-last, with size `nx`-by-`ny`-by-`nSources`;
- points are rows `[x y]`, so sources and receivers have size `n`-by-2;
- residual data are receiver-first/source-last, with size
  `nReceivers`-by-`nSources`.

The C++ storage convention is the direct linear equivalent:
`ix + nx * (iy + ny * source)`. This convention is shared by all language
bindings.

## C++ interface

The headers under `src/` expose `Grid2D`, validated single-source `solve`,
validated multi-source `solveMany`, and validated `projectRays`. `solveMany`
validates the shared slowness field once before solving independent sources in
parallel. Status enums report numerical tracing/solve failures; invalid inputs
raise `std::invalid_argument`.

## Tests

Current MATLAB correctness tests are deliberately independent of the frozen
pre-refactor outputs. After building, run:

```matlab
addpath tests/matlab
results = runAllTests;
```

`runAllTests` verifies analytic accuracy, source initialisation, input
validation and ray projection. It also checks that MATLAB is resolving
`eikonal.eikonalField` and `eikonal.rayProject` to the MEX binaries in this
repository rather than to a shadowing copy elsewhere on the path.

Historical regression data are kept separately under `tests/reference/`. They
are provenance rather than correctness tests: the current eikonal solver is
expected to differ from the frozen historical output because its causality and
source initialisation have been corrected. To inspect those differences:

```matlab
addpath tests/reference
results = runLegacyComparisons;
```

The legacy reference generators are retained only to document how the frozen
data were produced and should not normally be rerun with the current solver.

## Layout

- `src/` — language-independent C++ numerical kernels
- `matlab/` — MATLAB package path containing `+eikonal` MEX gateways, build function and generated MEX binaries
- `python/` — Python binding and Python tests
- `tests/matlab/` — current MATLAB correctness and validation tests
- `tests/reference/` — frozen historical outputs and comparison utilities
- `examples/matlab/` — MATLAB usage examples

The C++ kernels expose a shared `Grid2D`-based API so each language binding uses
the same numerical implementation.

## Python interface

The Python package is a thin NumPy/pybind11 interface to the same C++ kernels
used by MATLAB.

The Python interface follows exactly the same data convention as MATLAB:

```python
import numpy as np
import eikonal_solver as es

slowness = np.full((nx, ny), 1 / 1500.0)
centre = [cx, cy]
sources = np.array([[sx1, sy1], [sx2, sy2]])

travel_times = es.solve(slowness, dx, centre, sources, order=2)
# travel_times.shape == (nx, ny, n_sources)

projection = es.project_rays(
    travel_times, dx, centre, sources, receivers, residuals, ds
)
# projection.shape == (nx, ny)
```

Python outputs are Fortran-contiguous so the x-first C++ storage convention is
represented directly. Ordinary C-contiguous NumPy inputs are accepted and are
converted internally when necessary. For repeated large inversions, creating
persistent input fields with `np.asfortranarray` avoids that conversion.

Run the Python tests after installation with:

```bash
python -m unittest discover -s python/tests -v
```

## Supported platforms

The configured builds support Linux with a GCC-compatible compiler and Windows
with Microsoft Visual C++. The build fails explicitly on macOS because an
OpenMP toolchain has not been configured or tested here.

## Licence

This project is released under the MIT Licence. See `LICENSE`.
