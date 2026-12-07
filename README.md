# Source Term Integration

The aim of this research project was to test new numerical integration methods to improve upon earlier
results of integrating the Source function (S) used while simulating Black Hole accretion in General Relativistic Magneto-Hydrodynamics (GRMHD), building upon the code written by Dr Sudip K Garain. 

---
## Overview

This repository provides codes to test out various numerical integration techniques. We initially test out Simpson’s
1/3 method for numerical integration, Simpson's Composite method updating the weight factors for non-uniform spacing, followed by approaching with Multidimensional Volume Integration for improving the results.

## Installation

```bash
git clone https://github.com/deveshroff/source_term_integration.git
cd source_term_integration
```

### Expanding the Source Matrix - `bhac_supp.py`

This file contains the expanded version of the non zero terms of the Source Matrix (S_2_1, S_2_2 and S_tau) found using Sympy module, along with their reduced version in terms of known functions $\alpha$, $\beta$, $\sigma$ and $\sum$. We show the difference between the values of the source terms integrated using the raw forms and the reduced forms, as a sanity check of our work.

### Integration using Simpson's Methods - `bhac_simp.py`

Using the reduced forms of the source term functions, we compute the values of source terms over a range, away from the inner boundary, with pre-set values for variables like pressure, density, magnetic field, spin parameter etc. We use the center while computing the averages over a particular cell using the default Simpson's weight factors, and when using centroids we use the updated Simpson's composite weight factors for non-uniform spacing, and check their 4th order accuracy.

### Multidimensional Volume Integration - `2d_integration.py`

Here we show how to implement the 2D Finite Volume Integration in both Polar Coordinates and Cartesian Coordinates, and test with dummy function over different ranges of r and $\theta$. Function `integration_polar` lists the weight factors associated with the 5 points considered while integrating - center/centroid, left_i, right_i, up_j and down_j. Here the "i" index is associated with the radial direction and the "j" index is associated witht the $\theta$ direction.


### Report

A short brief write up about this project is also uploaded (`rp_report_shroff.pdf`), explaining the approaches used, along with the calculations for the Multidimensional Volume Integration, and the conclusion about the project.

### Plots

The folder `plots/` contains figures showing the variation of $M(r)$ in $r$ along the equitorial plane for various cases:

-  Simpson's 1/3 in comparison with Simpson's Composite Method.
-  Three point Finite Volume Method integrating along only the radial direction.
-  Five point Finite Volume Method cell average using radial and $\theta$ points.
-  Default Subroutine.
-  Comparison of default subroutine with 5 point FVM.


