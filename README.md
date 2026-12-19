# Optical slab transport benchmark

A photon starts halfway through a homogeneous slab and travels in a random direction. At each collision it either scatters isotropically or gets absorbed. A photon that reaches either face escapes.

```sh
python -m pip install -e .
python slab.py --check --profile results/profile.csv --refinement results/convergence.csv
```

The default slab has thickness 3, extinction coefficient 1 and albedo 0.75. Here are the results for 61 cells and 50,000 photon histories (seed 194).

| Outcome | Grid | Random walk |
| --- | ---: | ---: |
| Absorbed | 0.683834 | 0.68568 |
| Leaves through the left face | 0.158083 | 0.15702 |
| Leaves through the right face | 0.158083 | 0.15730 |

The grid solver integrates flight probabilities over each cell, then restarts scattered photons at the cell center. The walk keeps the actual collision locations. The 95% Wilson intervals printed alongside the estimates measure sampling error in the walk. The [grid refinement results](notes.md) give a sense of the error from using cell centers.

`profile.csv` records the expected number of collisions in each cell per emitted photon. Use an odd `--cells` value so the source falls at a cell center. To change the slab, set `--thickness`, `--extinction` and `--albedo`.

`--check` tests probability conservation and the two limits of pure absorption and pure scattering. Run `python -m unittest discover -v` for the full test suite.

The installed command is `optical-slab-transport-benchmark` (Python 3.9+). See the [MIT license](LICENSE).
