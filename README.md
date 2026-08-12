# eikonal_solver

A small C++ fast-marching eikonal solver with MATLAB MEX interfaces, together
with ray-based backprojection along travel-time gradients.

The numerical kernels live in `src/` and do not depend on MATLAB. MATLAB is
used only by the two MEX gateway files.

## Requirements

- MATLAB with a configured C++ MEX compiler (`mex -setup C++`)
- C++17
- OpenMP

The supplied build function currently supports Linux with a GCC-compatible
compiler and Windows with Microsoft Visual C++.

## Build

From the repository root in MATLAB:

```matlab
buildMex
```

This builds:

- `eikonalField.<mexext>`
- `rayProject.<mexext>`

in the repository root.

## MATLAB interface

The eikonal interface is:

```matlab
t = eikonalField(slowness, dx, centre, sources)
t = eikonalField(slowness, dx, centre, sources, order)
```

where:

- `slowness` is an `nx`-by-`ny` nodal slowness field;
- `dx` is the uniform grid spacing;
- `centre = [cx cy]` is the physical coordinate of the grid centre;
- `sources` is an `nSources`-by-2 array `[sx sy]`;
- `order` is `1` or `2`, with second order used by default.

The old `s0` argument has been removed. Local source initialisation is derived
from the nodal slowness field itself. For an off-grid source, slowness is
bilinearly interpolated to the source position and averaged with the relevant
neighbouring-node value over each short source-to-node segment.

Ray projection currently uses:

```matlab
projection = rayProject(dist, dx, cx, cy, ds, sx, sy, rx, ry, projMat)
```

Sources and receivers are checked against the node-centred grid extent.
Invalid grid spacing, non-finite inputs and non-positive slowness are rejected.

## Tests

The repository contains frozen legacy references as well as analytic and input
validation tests. After building, run:

```matlab
addpath test
results = runAllTests;
```

`runAllTests` also verifies that MATLAB is actually resolving `eikonalField`
and `rayProject` to the MEX binaries built in this repository, rather than to a
shadowing copy elsewhere on the path.

The legacy eikonal reference generator is retained only for provenance: it was
written for the historical seven-argument interface and should not normally be
rerun with the current solver.

## Layout

- `src/` — C++ numerical kernels and MATLAB MEX gateways
- `test/` — regression, analytic and validation tests
- `buildMex.m` — MATLAB build entry point

The C++ kernels expose a shared `Grid2D`-based API so additional language
bindings can use the same numerical implementation.
