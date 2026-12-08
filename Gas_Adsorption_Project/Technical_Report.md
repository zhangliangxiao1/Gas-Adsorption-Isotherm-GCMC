# Technical report — adsorption equilibrium and lattice GCMC

## Research question
Can simple equilibrium models describe measured pure-gas adsorption on 13X, and can a minimal grand canonical sampler reproduce an exact statistical-mechanical result?

## Experimental analysis
The dataset is from Jaschik et al. (2020), DOI 10.1016/j.dib.2020.105638, Tables 1–3. 272 observations become 253 pressure groups after averaging repeated rounded pressure values. Data come from the same published experiment; no independent lab or batch validation is available.

Langmuir: q=qmax bP/(1+bP). Freundlich: q=K P^m (m=1/n_F). Sips: q=qmax (bP)^n/[1+(bP)^n]. All parameters are positive; q and qmax are mmol/g, b is bar^-1, K has pressure-dependent units, m and n dimensionless. Nonlinear least squares minimizes sum of squared residuals in uptake units; no experimental variance weighting. Bounds are numerical, not physically established saturation limits. The deterministic pressure holdout groups rounded duplicates together before fitting. Test points lie mostly within the measured domain. Model selection is descriptive on this holdout; no additional final test set is claimed.

CO2 Sips test RMSE: 0.00959, 0.01490, 0.02092 mmol/g at 293, 313, 333 K. Langmuir has relatively large residuals, especially at lower pressures, suggesting one uniform-site model is insufficient for these data. A good Sips fit is not proof of a particular microscopic mechanism. N2 and O2 have smaller absolute uptake and lower absolute errors; compare only like quantities. At 313 and 333 K the O2 Sips qmax hits the numerical 1000 mmol/g upper bound, showing saturation capacity is not identifiable from near-linear measurements, not a real physical capacity. Consult jacobian_condition and at_bound in fit_metrics.csv. Parameter sensitivity is one-at-a-time ±10%, not a confidence interval. Pure-gas uptake ratios are not mixture selectivity.

## Thermodynamics
At fixed uptake, ln(P/P0) is regressed against 1/T with P0=1 bar. Qst=-R*slope, as a positive heat-release magnitude, under ideal-gas and standard isosteric assumptions. Inverse monotone PCHIP of experimental CO2 data uses only the overlapping nonzero loading range. The estimate spans 35.24–43.02 kJ/mol for 1.368–3.725 mmol/g (25 loadings); median 38.57 kJ/mol. Sips-based inverse interpolation provides a model-dependence check. Three temperatures constrain confidence; no independent uncertainty or direct calorimetry is available. These are not regeneration-energy estimates.

## Statistical mechanics and pair potentials
LJ U(r)=4 epsilon[(sigma/r)^12-(sigma/r)^6]; minimum at r=2^(1/6) sigma, U=-epsilon. Coulomb pair energy in vacuum (kJ/mol)=138.935456 q1 q2/r_nm for charges in units of e. Illustrative parameters only. A real FAU model requires a crystal structure, cation positions, molecular force fields, electrostatic summation, periodic boundaries, convergence and experimental validation.

Independent lattice sites have states 0/1. With dimensionless activity z=b(T)P, the grand partition function is Xi=(1+z)^M. Exact mean occupancy is theta=z/(1+z) and Var(N)=M theta(1-theta). Select a site uniformly and propose toggling its occupancy. Symmetric proposals give Metropolis insertion min(1,z) and deletion min(1,1/z). These differ from continuum GCMC acceptance ratios with volume and particle-number factors. The temperature law uses a hypothetical binding magnitude E=20 kJ/mol: b(T)=b_ref exp[E/R(1/T-1/T_ref)], b_ref=2 bar^-1 at 313 K. This is not a fitted molecular model.

128 sites, 80,000 trials, 16,000 discarded, every 16th post-burn sample retained (4000 values), 20 blocks, 3 independent seeds per condition; 11 pressures from 0.01 to 5 bar at 3 temperatures. Mean absolute occupancy error 0.000767 and max 0.002448 across 33 conditions. Block errors and between-replicate errors are reported separately. The sampler passes the predeclared engineering check max error <0.025. This is verification versus an exact solution, not validation against measured zeolite uptake. Acceptance includes burn-in; block SE is approximate and no formal convergence diagnostic beyond trace and independent repeats is claimed.

## Next steps
Obtain the original supplementary file to cross-check transcription; obtain independent datasets and measurement uncertainties; fit more physically motivated multisite models; validate mixture predictions with mixture data; only then implement atomistic simulations in an appropriate engine. For an Air Liquide-type study, use actual FAU structure and documented force field parameters, evaluate cation/electrostatic and temperature effects and validate against independent experimental isotherms.
