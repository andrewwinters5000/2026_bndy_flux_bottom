# Provably stable open boundaries for shallow water flows over variable bathymetry

[![License: MIT](https://img.shields.io/badge/License-MIT-success.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/github/1517049391.svg)](https://doi.org/10.5281/zenodo.25801220)

This repository contains information and code to reproduce the results presented in the
article
```bibtex
@online{winters2026bottom,
  title={Provably stable open boundaries for shallow water flows over variable bathymetry},
  author={Winters, Andrew R},
  year={2026},
  month={12},
  eprint={2612.49097},
  eprinttype={arxiv},
  eprintclass={math.NA}
}
```

If you find these results useful, please cite the article mentioned above. If you
use the implementations provided here, please **also** cite this repository as
```bibtex
@misc{winters2026bottomRepro,
  title={Reproducibility repository for
         "{P}rovably stable open boundaries for shallow water flows over variable bathymetry"},
  author={Winters, Andrew R},
  year={2026},
  howpublished={\url{https://github.com/andrewwinters5000/2026_bndy_flux_bottom}},
  doi={10.5281/zenodo.25801220}
}
```

## Abstract

We construct numerical boundary flux functions for the two-dimensional shallow water equations with a variable bottom topography that provably bound the boundary contribution to the total energy, which is the mathematical entropy, by external data in every flow regime.
In the spirit of Roe, the fluxes are built from characteristic variables and the signs of the flux Jacobian eigenvalues.
Here, however, the characteristic variables are nonlinear and derived from an energy analysis of the full nonlinear equations.
This analysis yields a one-parameter family of boundary matrices, and the free parameter is fixed by requiring congruence to the diagonal matrix of eigenvalues.
The bottom topography then enters the characteristic variables through the total water height and a solution dependent scaling.
We derive explicit fluxes for subcritical and supercritical inflow and outflow that are consistent, reduce to known versions in the absence of a bottom topography, and can be used in any discretization that weakly imposes boundary conditions through a numerical flux.
In numerical experiments with a high-order discontinuous Galerkin spectral element method, the fluxes remain stable on curved boundaries and in long-time simulations for which standard boundary treatments can crash, as well as when a moving shoreline crosses an open boundary.
We also show that the bound restricts the reference level of the bottom topography, e.g., when heights are measured from the mean sea level, and give a simple remedy.

## Numerical experiments

To reproduce the numerical experiments presented in this article, you need
to install [Julia](https://julialang.org/). The numerical experiments presented
in this article were performed using Julia v1.11.3.

First, you need to download this repository, e.g., by cloning it with `git`
or by downloading an archive via the GitHub interface. Then, you need to start
Julia in the `code` directory of this repository and follow the instructions
described in the `README.md` file therein.


## Author

Andrew R. Winters (Linköping University, Sweden)

## License

The code in this repository is published under the MIT license, see the
`LICENSE` file.


## Disclaimer

Everything is provided as is and without warranty. Use at your own risk!
