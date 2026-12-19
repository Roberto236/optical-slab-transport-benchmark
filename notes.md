# Grid refinement at optical thickness 3

Even the 15-cell grid conserves probability to machine precision. The absorption estimate still moves as we refine the grid, since every scattering event starts the next flight at a cell center.

These are the absorption probabilities from `results/convergence.csv` for the [default run](README.md).

| Cells | Absorption | Absolute change from previous grid |
| ---: | ---: | ---: |
| 15 | 0.68385119 | |
| 31 | 0.68384157 | 0.00000962 |
| 61 | 0.68383422 | 0.00000735 |
| 121 | 0.68382944 | 0.00000478 |

The last change is about 0.000005. For comparison, the 95% interval from the walk spans roughly 0.682 to 0.690. At 50,000 histories the walk has too much sampling noise to tell the two finest grids apart.

To compare finer grids, run `python slab.py --refinement results/fine.csv --grids 121 241 481`. The `max_change` column tracks the largest absolute change across absorption and both escape probabilities.

For related work on the choice of kernels in spatio-temporal models, see [Richardson, Kottas and Sansó](https://tr.soe.ucsc.edu/sites/default/files/technical-reports/UCSC-SOE-14-10.pdf).
