import numpy as np
from scipy.linalg import solve
from scipy.special import expn

LABELS = ("absorbed", "left_exit", "right_exit")


def transition(thickness, cells, extinction):
    """Return cell centers, the collision matrix and both escape probabilities.

    Column j gives the next collision probabilities for a flight starting
    at the center of cell j. The two escape arrays use the same source index.
    """
    validate_slab(thickness, extinction, 0)
    if not isinstance(cells, (int, np.integer)) or cells < 1:
        raise ValueError("cells must be a positive integer")
    edges = np.linspace(0.0, thickness, cells + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    lower = extinction * (edges[:-1, None] - centers)
    upper = extinction * (edges[1:, None] - centers)

    def signed_integral(tau):
        return 0.5 * np.sign(tau) * (1 - expn(2, np.abs(tau)))

    kernel = signed_integral(upper) - signed_integral(lower)
    left = 0.5 * expn(2, extinction * centers)
    right = 0.5 * expn(2, extinction * (thickness - centers))
    return centers, kernel, left, right


def validate_slab(thickness, extinction, albedo):
    if not np.isfinite([thickness, extinction, albedo]).all():
        raise ValueError("slab parameters must be finite")
    if thickness <= 0 or extinction <= 0 or not 0 <= albedo <= 1:
        raise ValueError("positive thickness/extinction and albedo in [0, 1] required")


def deterministic(thickness, cells, extinction, albedo):
    """Solve the finite-volume collision balance for a midpoint source."""
    validate_slab(thickness, extinction, albedo)
    if cells < 3 or cells % 2 != 1:
        raise ValueError("use at least three cells and an odd count for a centered source")
    x, kernel, left, right = transition(thickness, cells, extinction)
    source = cells // 2
    visits = solve(np.eye(cells) - albedo * kernel, kernel[:, source])
    emissions = albedo * visits
    outcome = np.array(
        [
            (1 - albedo) * visits.sum(),
            left[source] + left @ emissions,
            right[source] + right @ emissions,
        ]
    )
    radius = float(np.linalg.eigvalsh(kernel)[-1])
    return x, visits, outcome, albedo * radius


def walk(thickness, extinction, albedo, histories, seed):
    validate_slab(thickness, extinction, albedo)
    if histories < 2 or seed < 0:
        raise ValueError("histories must exceed one and seed must be nonnegative")
    rng = np.random.default_rng(seed)
    now = np.full(histories, thickness / 2)
    tallies = np.zeros(3, dtype=np.int64)
    steps = 0
    while len(now):
        mu = rng.uniform(-1.0, 1.0, len(now))
        stop = now + mu * rng.exponential(1.0 / extinction, len(now))
        inside = (stop > 0) & (stop < thickness)
        tallies[1] += np.count_nonzero(stop <= 0)
        tallies[2] += np.count_nonzero(stop >= thickness)
        collision = stop[inside]
        scattered = rng.random(len(collision)) < albedo
        tallies[0] += np.count_nonzero(~scattered)
        now = collision[scattered]
        steps += 1
        if steps == 20000 and len(now):
            raise RuntimeError("walk exceeded step budget; try a thinner or more absorbing slab")
    fractions = tallies / histories
    # Wilson bounds remain meaningful when no histories enter an outcome.
    z = 1.95996398454
    denom = 1 + z**2 / histories
    mid = (fractions + z**2 / (2 * histories)) / denom
    half = z * np.sqrt(fractions * (1 - fractions) / histories + z**2 / (4 * histories**2)) / denom
    return fractions, np.maximum(mid - half, 0), np.minimum(mid + half, 1)


def refinement(thickness, extinction, albedo, counts=(15, 31, 61, 121)):
    """Track mesh-to-mesh changes separately from the random walk uncertainty."""
    rows = []
    previous = None
    for cells in counts:
        if rows and cells <= rows[-1]["cells"]:
            raise ValueError("cell counts must increase")
        _, visits, probabilities, radius = deterministic(thickness, cells, extinction, albedo)
        rows.append(
            {
                "cells": cells,
                **dict(zip(LABELS, probabilities)),
                "expected_collisions": visits.sum(),
                "spectral_radius": radius,
                "closure_error": abs(probabilities.sum() - 1),
                "max_change": "" if previous is None else np.max(np.abs(previous - probabilities)),
            }
        )
        previous = probabilities
    if len(rows) < 2:
        raise ValueError("select at least two grid sizes")
    return rows
