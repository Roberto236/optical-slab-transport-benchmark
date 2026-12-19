# Slab benchmark

```sh
python -m pip install -r requirements.txt
python slab.py --check --profile profile.csv
```

One homogeneous slab, an isotropic midpoint source and open boundaries. Compare the grid solution to the continuous particle walk. The profile reports expected collisions per cell per source photon.

Try 15, 31, 61 and 121 cells at fixed optical thickness. Next, split the slab into two materials and check probability closure.

Background: Richardson, Kottas and Sansó, integro-difference kernel models (2017–2020).
