import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.special import expn

from .solver import LABELS, deterministic, refinement, transition, walk


def write_profile(path, x, visits):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x", "expected_collision_count_in_cell"])
        writer.writerows(zip(x, visits))


def quick_checks():
    _, kernel, left, right = transition(2.5, 31, 0.8)
    np.testing.assert_allclose(kernel.sum(axis=0) + left + right, 1.0, atol=5e-14)
    _, _, pure_absorption, radius = deterministic(2.5, 31, 0.8, 0)
    one_side = 0.5 * expn(2, 1.0)
    np.testing.assert_allclose(pure_absorption, [1 - 2 * one_side, one_side, one_side])
    assert radius == 0
    _, _, pure_scattering, _ = deterministic(2.5, 31, 0.8, 1)
    np.testing.assert_allclose(pure_scattering, [0.0, 0.5, 0.5], atol=5e-14)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--thickness", type=float, default=3.0)
    parser.add_argument("--extinction", type=float, default=1.0)
    parser.add_argument("--albedo", type=float, default=0.75)
    parser.add_argument("--cells", type=int, default=61)
    parser.add_argument("--histories", type=int, default=50000)
    parser.add_argument("--seed", type=int, default=194)
    parser.add_argument("--profile", type=Path)
    parser.add_argument("--refinement", type=Path, help="write a grid convergence table")
    parser.add_argument("--grids", nargs="+", type=int, default=[15, 31, 61, 121])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        quick_checks()
    try:
        x, visits, reference, radius = deterministic(
            args.thickness, args.cells, args.extinction, args.albedo
        )
        estimates, lower, upper = walk(
            args.thickness, args.extinction, args.albedo, args.histories, args.seed
        )
        if args.refinement:
            rows = refinement(args.thickness, args.extinction, args.albedo, args.grids)
            args.refinement.parent.mkdir(parents=True, exist_ok=True)
            with args.refinement.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"spectral radius of scattering operator: {radius:.6f}")
    for i, label in enumerate(LABELS):
        print(
            f"{label:>10}  grid {reference[i]:.6f}  walk {estimates[i]:.6f}"
            f"  MC 95% [{lower[i]:.6f}, {upper[i]:.6f}]"
        )
    print(f"probability closure: {reference.sum():.12f}")
    if args.profile:
        write_profile(args.profile, x, visits)
