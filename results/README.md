# Results

The `sample` directory contains MATLAB data from completed 500-realization simulations:

- `Results_K_vs_Performance_Rician_mp.mat`: user-load comparison for Fig. 3.
- `Results_Power_vs_Performance_Rician.mat`: transmit-power and aperture-size experiment for Fig. 4.
- `Results_Uncertainty.mat`: imperfect-CSI experiment associated with Table II.

Running `Fig3.m`, `Fig4.m`, or `Table_II.m` creates `results/generated/` and writes the corresponding new result file there. The simulations intentionally use no fixed random seed, so independently generated values will differ slightly.

