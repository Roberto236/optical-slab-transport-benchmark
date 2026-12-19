"""Compare a grid transport solver against continuous random walks in a homogeneous optical slab."""

from .solver import deterministic, refinement, transition, walk

__all__ = ["deterministic", "refinement", "transition", "walk"]
