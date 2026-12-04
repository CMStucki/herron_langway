# Herron-Langway firn densification model

This repository contains the implementation of the Herron-Langway (1980) firn densification model used in "Lock-in Depth Variability between Dome C and Little Dome C: Insights into Low-Accumulation Firn Physics in East Antarctica" (Stucki et al.)

The Herron and Langway (1980) model calculates the density profile of firn and ice in a glacier or ice sheet based on various parameters such as temperature, accumulation rate, and initial snow density. For a complete scientific description of the model, please see the original publication :

M. M. Herron and C. C. Langway, “Firn Densification: An Empirical Model,” Journal of Glaciology, vol. 25, no. 93, pp. 373–385, 1980. https://doi.org/10.3189/S0022143000015239

# How to use ?

This repository contains 3 python files to reproduce the simulations using Herron Langway model presented in Stucki et al.


The `run_all.sh` script directly executes all the simulations.

- `herron_langway.py` is the basic implementation of the equations described in the original paper. It is used as a library by the two other scripts, but also as a standalone script to compute present day density profiles. In this second case, it is possible to compute the density profiles at two sites of the East Antarctic Plateau, Dome C (DC) and Little Dome C (LDC) that have different accumulation rates. It is necessary to provide the site name as an argument when executing the script in the terminal, for instance `python herron_langway.py DC`. The obtained lock-in-depth is printed after the execution, and the obtained density profile is saved as a `.csv` file.

- `hl_paleo.py` uses the `herron_langway` library to simulate the evolution of the lock-in depth at a given site. It requires an input data file with temperature and accumulation scenario for the simulated site that is automatically downloaded from the associated zenodo record https://doi.org/10.5281/zenodo.23373243 at the begining of the script execution. For each date of the scenario, it computes the LID for the corresponding temperature and accumulation.

- `hl_sensitivity_test.py` using the `herron_langway` library, performs density profile calculations for varying temperatures accumulation rates and surface densities. Results are saved as a plot in `.pdf` format.


## Requirements

Required python libraries are `numpy`, `matplotlib` and `zenodo_get`, and `python>=3.10` is also required. They can be installed from any standard python packages manager. It might be relevant to set up a dedicated python environment, for instance using :

```
mamba create -n hl python=3.13 numpy matplotlib zenodo_get
mamba activate hl
```