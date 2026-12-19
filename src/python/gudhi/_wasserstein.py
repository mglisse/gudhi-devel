# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.

__license__ = "MIT"

import numpy as np
from numpy.typing import ArrayLike

from . import _wasserstein_ext


def _diagram(points):
    values = np.asarray(points, dtype=np.float64)
    if values.shape == (0,):
        return values.reshape(0, 2)
    if values.ndim != 2 or values.shape[1] != 2:
        raise ValueError("Expected a diagram of shape (n, 2)")
    return values


def wasserstein_distance(
    X: ArrayLike,
    Y: ArrayLike,
    order: float = 1,
    internal_p: float = np.inf,
    delta: float = 0.01,
    matching: bool = False,
    *,
    method: str = "auto",
    return_bounds: bool = False,
):
    """Compute the Wasserstein distance using GUDHI's experimental CPU solver.

    Parameters:
        X (array-like): First diagram of shape (n, 2), with birth <= death.
        Y (array-like): Second diagram of shape (m, 2). Infinite endpoints and
            diagonal points are supported in both diagrams.
        order (float): Finite Wasserstein exponent at least 1.
        internal_p (float): Ground norm exponent at least 1, including positive infinity.
        delta (float): Finite positive relative tolerance on the distance.
        matching (bool): Append an array of index pairs to the result. The
            indices refer to the original inputs, with -1 for the diagonal.
            The matching can be approximate unless method="optimal".
        method (str): "auto" specializes common births or deaths and some
            small grids, then chooses a sparse solver. "auction" and "paths"
            select the sparse auction and shortest augmenting paths explicitly.
            "optimal" requires proof of matching optimality even when delta
            is large. It can specialize common births, deaths and repeated
            points. On general diagrams it uses shortest augmenting paths,
            sometimes initialized by an auction. The distance is still
            subject to floating-point rounding.
        return_bounds (bool): Return both distance bounds.

    Returns:
        By default the upper bound U. With return_bounds=True, returns (L, U)
        with L <= true distance <= U <= (1 + delta) * L. With matching=True
        returns (U, pairs) or (L, U, pairs). Incompatible counts of essential
        intervals give infinite distance and None for the matching.

    Raises:
        ValueError: If a diagram or parameter is invalid.
        RuntimeError: If the solver cannot certify the requested accuracy or
            prove optimality when method="optimal". Large exponents can
            exhaust the available range. Nearly tied assignments can
            require more precision than the solver provides.

    """
    return _wasserstein_ext._wasserstein_distance(
        _diagram(X), _diagram(Y), order, internal_p, delta, matching, method, return_bounds
    )
