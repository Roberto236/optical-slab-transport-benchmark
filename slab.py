import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import solve
from scipy.special import expn


LABELS = ("absorbed", "left_exit", "right_exit")


def transition(thickness, cells, extinction):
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
    validate_slab(thickness, extinction, albedo)
    if cells < 3 or cells % 2 != 1:
        raise ValueError("use at least three cells and an odd count for a centered source")
    x, kernel, left, right = transition(thickness, cells, extinction)
    source = cells // 2
    visits = solve(np.eye(cells) - albedo * kernel, kernel[:, source])
    emissions = albedo * visits
    outcome = np.array([(1 - albedo) * visits.sum(),
                        left[source] + left @ emissions, right[source] + right @ emissions])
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
    denom = 1 + z ** 2 / histories
    mid = (fractions + z ** 2 / (2 * histories)) / denom
    half = z * np.sqrt(fractions * (1 - fractions) / histories + z ** 2 / (4 * histories ** 2)) / denom
    return fractions, np.maximum(mid - half, 0), np.minimum(mid + half, 1)


def write_profile(path, x, visits):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x", "expected_collision_count_in_cell"])
        writer.writerows(zip(x, visits))


def quick_checks():
    _, kernel, left, right = transition(2.5, 31, 0.8)
    np.testing.assert_allclose(kernel.sum(axis=0) + left + right, 1., atol=5e-14)
    _, _, pure_absorption, radius = deterministic(2.5, 31, 0.8, 0)
    one_side = 0.5 * expn(2, 1.)
    np.testing.assert_allclose(pure_absorption, [1 - 2 * one_side, one_side, one_side])
    assert radius == 0
    _, _, pure_scattering, _ = deterministic(2.5, 31, 0.8, 1)
    np.testing.assert_allclose(pure_scattering, [0., 0.5, 0.5], atol=5e-14)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--thickness", type=float, default=3.)
    parser.add_argument("--extinction", type=float, default=1.)
    parser.add_argument("--albedo", type=float, default=0.75)
    parser.add_argument("--cells", type=int, default=61)
    parser.add_argument("--histories", type=int, default=50000)
    parser.add_argument("--seed", type=int, default=194)
    parser.add_argument("--profile", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        quick_checks()
    try:
        x, visits, reference, radius = deterministic(args.thickness, args.cells, args.extinction, args.albedo)
        estimates, lower, upper = walk(args.thickness, args.extinction, args.albedo, args.histories, args.seed)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"spectral radius of scattering operator: {radius:.6f}")
    for i, label in enumerate(LABELS):
        print(f"{label:>10}  grid {reference[i]:.6f}  walk {estimates[i]:.6f}"
              f"  MC 95% [{lower[i]:.6f}, {upper[i]:.6f}]")
    print(f"probability closure: {reference.sum():.12f}")
    if args.profile:
        write_profile(args.profile, x, visits)
