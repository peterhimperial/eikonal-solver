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

in the repository root. Generated MEX files are ignored by Git.

## MATLAB interface

The historical eikonal interface is retained for compatibility:

```matlab
t = eikonalField(slowness, s0, dx, cx, cy, sx, sy)
t = eikonalField(slowness, s0, dx, cx, cy, sx, sy, order)
```

`order` is `1` or `2`, with second order used by default. The `s0` argument is
historical and is currently unused by the numerical solver; it is retained so
existing MATLAB code continues to run.

Ray projection uses:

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

## Layout

- `src/` — C++ numerical kernels and MATLAB MEX gateways
- `test/` — regression, analytic and validation tests
- `buildMex.m` — MATLAB build entry point

The next interface layer can therefore call the same C++ kernels without
replicating the numerical implementation.
