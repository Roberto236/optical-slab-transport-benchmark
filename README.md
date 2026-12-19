# Optical slab transport benchmark

An isotropic source at the midpoint of a homogeneous slab emits light in random directions. Each history ends in absorption or escape through one of two open faces. The benchmark compares a discrete collision balance with a continuous random walk.

## Run both solvers

```sh
python -m pip install -e .
python slab.py --check --profile results/profile.csv --refinement results/convergence.csv
python -m unittest discover -v
```

Use Python 3.9 or later. The installed command is `optical-slab-transport-benchmark`. Change the thickness, extinction coefficient and scattering probability with `--thickness`, `--extinction` and `--albedo`. The default simulation uses 50,000 independent histories and seed 194.

## What to check

The deterministic solver integrates each flight probability over a destination cell, then places the next emission at its center. It uses an odd number of cells so the source lies at a center. The continuous walk samples flight lengths and directions independently of the grid.

- Each column of the collision matrix plus its two exit probabilities should sum to one.
- At zero albedo, the probability of leaving through one particular face equals half the exponential integral E₂ at half the optical thickness.
- At unit albedo with a centered source, the two faces each receive half the emitted light.
- The printed 95% Wilson intervals describe simulation uncertainty for each outcome. Mesh error is a separate quantity.

The profile records expected collisions per cell per emitted photon. The refinement CSV tracks the largest change in any of the three probabilities from one grid to the next. The default grids have 15, 31, 61 and 121 cells. Override them with `--grids 21 41 81 161`.

The current solver assumes one material. A two-material extension would need to preserve optical distance across the interface in the random walk and in the collision integrals. The homogeneous case gives a check when both materials are identical.

The [MIT license](LICENSE) covers the code.
