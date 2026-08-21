"""Fast-marching eikonal solving and ray projection.

Spatial arrays are x-first throughout: ``field[ix, iy]`` is the value at
``x[ix], y[iy]``. Multi-source travel-time fields are source-last with shape
``(nx, ny, n_sources)``.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

from ._core import project_rays_into as _project_rays_into
from ._core import solve_into as _solve_into

__all__ = ["solve", "project_rays"]
__version__ = "0.1.0"


def _centre(centre: Sequence[float]) -> tuple[float, float]:
    values = np.asarray(centre, dtype=np.float64)
    if values.ndim != 1 or values.size != 2:
        raise ValueError("centre must contain exactly [cx, cy].")
    return float(values[0]), float(values[1])


def _points(points, name: str) -> np.ndarray:
    values = np.asarray(points, dtype=np.float64)
    if values.ndim == 1 and values.shape == (2,):
        values = values.reshape(1, 2)
    if values.ndim != 2 or values.shape[1] != 2 or values.shape[0] == 0:
        raise ValueError(f"{name} must have shape (n, 2), with rows [x, y].")
    return np.asfortranarray(values)


def solve(slowness, dx: float, centre, sources, order: int = 2) -> np.ndarray:
    """Solve travel-time fields for one or more sources.

    Parameters
    ----------
    slowness : array_like, shape (nx, ny)
        Nodal slowness field. The first dimension is x and the second is y.
    dx : float
        Uniform spatial grid spacing.
    centre : array_like, shape (2,)
        Grid-centre coordinate ``[cx, cy]``.
    sources : array_like, shape (n_sources, 2)
        Source coordinates, one ``[x, y]`` pair per row. A single pair is also
        accepted.
    order : {1, 2}, default 2
        Fast-marching update order.

    Returns
    -------
    numpy.ndarray, shape (nx, ny, n_sources)
        Source-last travel-time fields. The returned array is Fortran
        contiguous so its storage matches the C++ x-first convention directly.
    """
    slow = np.asfortranarray(slowness, dtype=np.float64)
    if slow.ndim != 2:
        raise ValueError("slowness must have shape (nx, ny).")

    source_array = _points(sources, "sources")
    cx, cy = _centre(centre)

    output = np.empty(
        (slow.shape[0], slow.shape[1], source_array.shape[0]),
        dtype=np.float64,
        order="F",
    )
    _solve_into(slow, float(dx), cx, cy, source_array, int(order), output)
    return output


def project_rays(
    travel_times,
    dx: float,
    centre,
    sources,
    receivers,
    residuals,
    ds: float,
) -> np.ndarray:
    """Deposit residuals along finite-width travel-time-gradient rays.

    ``travel_times`` must have shape ``(nx, ny, n_sources)`` and ``residuals``
    must have shape ``(n_receivers, n_sources)``. Spatial dimensions are
    x-first and source is always the last travel-time dimension.

    Each ray is traced from its receiver towards its source in steps ``ds``
    along the negative normalised travel-time gradient. Accepted segments
    deposit ``residual * dx`` with transverse Hann weight
    ``0.5 * (1 + cos(pi*d/(2*dx)))`` for perpendicular distance
    ``d <= 2*dx``. Contributions accumulate without further normalisation.
    """
    times = np.asfortranarray(travel_times, dtype=np.float64)
    if times.ndim != 3:
        raise ValueError(
            "travel_times must have shape (nx, ny, n_sources), including "
            "the trailing singleton source dimension for one source."
        )

    source_array = _points(sources, "sources")
    receiver_array = _points(receivers, "receivers")
    residual_array = np.asfortranarray(residuals, dtype=np.float64)
    cx, cy = _centre(centre)

    output = np.empty(times.shape[:2], dtype=np.float64, order="F")
    _project_rays_into(
        times,
        float(dx),
        cx,
        cy,
        source_array,
        receiver_array,
        residual_array,
        float(ds),
        output,
    )
    return output
