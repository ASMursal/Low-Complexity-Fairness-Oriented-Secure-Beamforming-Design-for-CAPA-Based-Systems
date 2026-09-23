# Low-Complexity Fairness-Oriented Secure Beamforming Design for CAPA-Based Systems

This repository contains the MATLAB simulation code accompanying the paper:

> **Low-Complexity Fairness-Oriented Secure Beamforming Design for CAPA-Based Systems**  
> Ali Mursal, Ali A. Nasir, Samir Al-Ghadhban, Saad Al-Ahmadi, Suhaib M. Al-Basit, and Abdullah Algarni  
> *IEEE Wireless Communications Letters*, vol. 15, pp. 3851-3855, 2026  
> [https://doi.org/10.1109/LWC.2026.3707689](https://doi.org/10.1109/LWC.2026.3707689)

## Overview

The code studies fairness-aware physical-layer security in a downlink continuous-aperture array (CAPA) system serving multiple legitimate users in the presence of multiple eavesdroppers. It implements the proposed calculus-of-variations geometric mean secrecy rate (CoV-GMSR) algorithm and the comparison methods used in the numerical results.

The proposed method directly optimizes the continuous-aperture current distributions through integration-free iterative updates. The simulations evaluate minimum secrecy rate (MSR), sum secrecy rate (SSR), secrecy-rate variance, transmit power, aperture size, user load, and robustness to imperfect channel state information (CSI).

The implemented comparison methods are:

- Fourier-based MMSR (F-MMSR)
- Fourier-based GMSR (F-GMSR)
- CoV-based geometric mean rate maximization (GMR)
- Sum-secrecy-rate maximization (SSR-Sun)

## Repository Structure

```text
.
|-- code/
|   |-- Main.m
|   |-- Fig3.m
|   |-- Fig4.m
|   |-- Table_II.m
|   |-- CAPA_CoV_GMSR.m
|   |-- CAPA_CoV_GMSR_uncertianity.m
|   |-- CAPA_CoV_SSR_Sun.m
|   |-- CAPA_F_GMSR.m
|   |-- CAPA_F_MMSR2.m
|   |-- BCD_CoV_GMR.m
|   `-- Correlation_Matrix_Rician_mp.m
|-- figures/
|   |-- reference/
|   `-- generated/         # Created when an experiment is run
|-- results/
|   |-- sample/
|   `-- generated/         # Created when an experiment is run
|-- CITATION.cff
|-- MATLAB_environment.txt
|-- THIRD_PARTY_NOTICES.md
`-- .gitignore
```

### Main scripts

- `Main.m`: runs a single realization of the proposed CoV-GMSR algorithm and reports the resulting performance.
- `Fig3.m`: runs the user-load experiment for Fig. 3 and compares F-MMSR, CoV-GMSR, F-GMSR, SSR-Sun, and GMR.
- `Fig4.m`: runs the transmit-power and aperture-size experiment for Fig. 4.
- `Table_II.m`: evaluates imperfect CSI, prints the table data in the MATLAB Command Window, and plots MSR, SSR, and the GMSR objective versus uncertainty.

### Algorithm files

- `CAPA_CoV_GMSR.m`: proposed CoV-GMSR algorithm under perfect CSI.
- `CAPA_CoV_GMSR_uncertianity.m`: proposed algorithm for the imperfect-CSI experiment. The filename retains the spelling used by the simulation scripts.
- `CAPA_CoV_SSR_Sun.m`: SSR-maximization benchmark.
- `CAPA_F_GMSR.m`: Fourier-discretized GMSR benchmark.
- `CAPA_F_MMSR2.m`: Fourier-discretized MMSR benchmark implemented using CVX.
- `BCD_CoV_GMR.m`: CoV-based GMR benchmark.
- `Correlation_Matrix_Rician_mp.m`: Rician multipath channel, correlation-matrix, and Fourier-channel construction.

## Paper-to-Code Map

| Paper item | MATLAB entry point |
|---|---|
| Proposed CoV-GMSR algorithm (Algorithm 1) | `CAPA_CoV_GMSR.m` |
| MSR, SSR, and variance versus number of users (Fig. 3) | `Fig3.m` |
| MSR and SSR versus power and aperture size (Fig. 4) | `Fig4.m` |
| Imperfect-CSI results (Table II) | `Table_II.m` |
| Single-realization example | `Main.m` |
| Analytical complexity comparison (Table I) | Derived analytically in the paper |

## Requirements

The final simulations were generated using:

- MATLAB R2023b
- Windows 11, 64-bit
- Parallel Computing Toolbox for the `parfor` Monte Carlo loops
- [CVX for MATLAB](https://cvxr.com/cvx/) for the F-MMSR benchmark in `CAPA_F_MMSR2.m`

After installing CVX, run `cvx_setup` and confirm that CVX is on the MATLAB path. CVX is needed by `Fig3.m`; it is not needed for the proposed CoV-GMSR method itself.

## How to Run

1. Clone or download the repository.
2. Start MATLAB R2023b or a compatible release.
3. Set the `code` directory as the MATLAB current folder.
4. Start a parallel pool if desired. MATLAB can also create one automatically when a `parfor` loop is reached.
5. Run the desired script:

```matlab
Main       % Single-realization evaluation
Fig3       % User-load comparison for Fig. 3
Fig4       % Power and aperture-size results for Fig. 4
Table_II   % Imperfect-CSI study and table data
```

The full scripts use 500 Monte Carlo realizations and can take substantial time, especially `Fig3.m`, which calls the CVX-based F-MMSR benchmark. For a quick functional test, temporarily reduce `numRealizations` near the beginning of the relevant script.

The experiment scripts save new 300-dpi PNG files under `figures/generated/` and MATLAB data files under `results/generated/`. Existing reference outputs are not overwritten.

## Principal Simulation Parameters

| Parameter | Default value |
|---|---:|
| Carrier frequency | 2.4 GHz |
| Legitimate users in the baseline setting | 10 |
| Eavesdroppers | 3 |
| CAPA area in the baseline setting | 0.25 m² |
| Transmit-power budget in the baseline setting | 0.1 A² |
| Noise power | 5.6 × 10⁻³ V²/m² |
| Rician factor | 1 |
| Gauss-Legendre order per aperture dimension | 20 |
| Monte Carlo realizations | 500 |
| Horizontal receiver region | −5 m to 5 m |
| Vertical receiver distance | 15 m to 30 m |

## Reproducibility Notes

The simulations intentionally use independently generated random locations, scattering coefficients, and channel perturbations without fixing the random-number seed. Consequently, a new run should reproduce the reported trends but will not reproduce every numerical value exactly.

The supplied files under `results/sample/` and `figures/reference/` are reference outputs from completed 500-realization runs. Because no fixed seed is imposed, the sample data and reference images may come from different independent Monte Carlo runs.

No realization is accepted or rejected according to which algorithm performs better. The averages are formed over all simulated realizations.

## Reference Figures

### Figure 3: performance versus number of users

![Minimum secrecy rate versus number of users](figures/reference/Figure_3a_MSR.png)

![Sum secrecy rate versus number of users](figures/reference/Figure_3b_SSR.png)

### Figure 4: performance versus power and aperture size

![MSR and SSR versus power and aperture size](figures/reference/Figure_4.png)

The additional secrecy-rate variance plot and the three imperfect-CSI plots are also provided under `figures/reference/`.

## Third-Party Attribution

The MATLAB files include the `lgwt` Gauss-Legendre quadrature routine written by Greg von Winckel. The original submission is available from MATLAB Central File Exchange: [Legendre-Gauss Quadrature Weights and Nodes](https://www.mathworks.com/matlabcentral/fileexchange/4540-legendre-gauss-quadrature-weights-and-nodes).

See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for the attribution notice.

## Citation

If you use this code in your research, please cite the accompanying paper:

```bibtex
@ARTICLE{Mursal2026LowComplexity,
  author  = {Mursal, Ali and Nasir, Ali A. and Al-Ghadhban, Samir and
             Al-Ahmadi, Saad and Al-Basit, Suhaib M. and Algarni, Abdullah},
  journal = {IEEE Wireless Communications Letters},
  title   = {Low-Complexity Fairness-Oriented Secure Beamforming Design for
             CAPA-Based Systems},
  year    = {2026},
  volume  = {15},
  pages   = {3851--3855},
  doi     = {10.1109/LWC.2026.3707689}
}
```

GitHub and other citation-aware services can also read the metadata in `CITATION.cff`.

## Acknowledgment

This work was supported by King Fahd University of Petroleum and Minerals (KFUPM), DROC, and the Interdisciplinary Research Center for Communication Systems and Sensing (IRC-CSS) under project INCS2616.

## License Status

No open-source license is currently granted. A licensing decision will be added after the applicable institutional intellectual-property review is completed.
