# CREMAET 1.1

[![DOI (all versions): 10.5281/zenodo.25287715](https://zenodo.org/badge/DOI/10.5281/zenodo.25287715.svg)](https://doi.org/10.5281/zenodo.25287715 "CREMAET on Zenodo — all versions")

**C**ode for **Re**lativistic **M**agnetized **A**ccretion: **E**quilibrium **T**ori. CREMAET computes stationary, axisymmetric, non-self-gravitating tori in Kerr spacetimes and numerical black-hole spacetimes with scalar hair. It supports a toroidal magnetic field and constant or variable specific angular momentum.

## Getting started

For a first run, follow **Section 3** of the [user guide (PDF)](CREMAET_1.1_Guide.pdf). It walks through a complete example for each spacetime, from preparing the metric to checking the results. Sections 1 and 2 explain the equilibrium model and the input parameters.

CREMAET requires Python 3.9 or later, NumPy, SciPy, Matplotlib and GNU Fortran. It runs directly from either of the following directories:

| Directory | Metric options |
| --- | --- |
| `Kerr/` | Generate the metric from the mass and angular momentum in `StatDisk/first_metric_parameters.dat` (the default), or supply existing metric tables. |
| `ScalarHair/` | Supply `StatDisk/initial_metric_data.dat` and `StatDisk/metric_parameters.dat` for the same numerical spacetime. The guide links to a public dataset. |

In either directory, you can launch a model from the command line or call `StatDisk.compute_model` from Python. Set the disc parameters in `StatDisk/disk_model.json`. Use `StatDisk/launcher_parameters.json` to choose whether to refine the input grid or use it directly, and to select the plots to generate.

Each run saves its summaries under `StatDisk/Results/` and archives the inputs and full-resolution tables in `raw_tables.zip` alongside them. Section 4 explains how to extract and read the initial fluid data for BHAC. Appendix A lists the output files and Appendix B defines the quantities in the summaries.

## How to cite CREMAET

The DOI badge above covers all releases. Please cite the **version of CREMAET you used**. For version 1.1, the [software citation](CITATION.cff) is:

> Gimeno-Soler, S. (2026). *CREMAET — Code for Relativistic Magnetized Accretion: Equilibrium Tori* (Version 1.1) [Computer software]. Zenodo. <https://doi.org/10.5281/zenodo.25287716>

For the equilibrium construction, please also cite [Gimeno-Soler et al. (2021), *Physical Review D* **104**, 103008](https://doi.org/10.1103/PhysRevD.104.103008).

## Publications

- **2019** · S. Gimeno-Soler, J. A. Font, C. Herdeiro & E. Radu. [Magnetized accretion disks around Kerr black holes with scalar hair: Constant angular momentum disks](https://doi.org/10.1103/PhysRevD.99.043002). *Phys. Rev. D* **99**, 043002.

  Using an early, unpublished version of the code, the authors compared the structure and thermodynamics of magnetized tori around Kerr black holes with and without scalar hair. Each torus had constant specific angular momentum.

- **2021** · S. Gimeno-Soler, J. A. Font, C. Herdeiro & E. Radu. [Magnetized accretion disks around Kerr black holes with scalar hair: Nonconstant angular momentum disks](https://doi.org/10.1103/PhysRevD.104.103008). *Phys. Rev. D* **104**, 103008.

  A later, unpublished version extended these models to specific angular momentum profiles that vary with radius in the equatorial plane. The authors used von Zeipel cylinders to determine the distribution away from the equator.

- **2024** · S. Gimeno-Soler, O. M. Pimentel, F. D. Lora-Clavijo, A. Cruz-Osorio & J. A. Font. [Magnetized tori with magnetic polarization around Kerr black holes: Variable angular momentum disks](https://doi.org/10.1103/PhysRevD.110.023023). *Phys. Rev. D* **110**, 023023.

  The authors studied how magnetic polarization affects Kerr tori with variable specific angular momentum. The implementation of the magnetic susceptibility prescription is not yet present in the public version of CREMAET.

## Credits

### Author

**[Sergio Gimeno-Soler](https://orcid.org/0000-0002-5352-4882)** created CREMAET and developed the core numerical routines for constructing magnetized equilibrium tori.

### Contributors

**[Miquel Llorens-Monteagudo](https://orcid.org/0000-0003-4984-2527)** optimized an earlier version of the code, substantially reducing its runtime. He also designed the Python package structure and launch interface that CREMAET still uses today.

**[Inês Rainho](https://orcid.org/0000-0003-4937-0638)** identified bugs in CREMAET and helped develop the module that exports initial data for BHAC.

## License

CREMAET is distributed under the [GNU General Public License, version 3 only](LICENSE) (GPL-3.0-only).
