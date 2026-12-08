# Gas Adsorption Isotherm Modeling & Lattice GCMC

A self-contained educational research project on pure-gas adsorption by commercial zeolite 13X Grace. It combines published experimental equilibrium data, nonlinear regression, temperature-dependent thermodynamics, and a simplified grand canonical Monte Carlo (GCMC) algorithm.

**Scope:** independent learning project, not commissioned by or affiliated with Air Liquide. Experimental analysis and lattice GCMC are separate modules. No atomistic FAU simulation, Materials Studio, RASPA, charge-transfer parameterization or low-temperature quantum correction is claimed.

## Results

272 published data points, 253 unique pressure groups, 9 gas/temperature combinations, 27 nonlinear fits and 33 GCMC conditions (3 independent seeds each).

| CO2 temperature | Langmuir RMSE | Freundlich RMSE | Sips RMSE | Sips R² |
|---|---:|---:|---:|---:|
| 293 K | 0.27529 | 0.14248 | 0.00959 | 0.999905 |
| 313 K | 0.25340 | 0.10261 | 0.01490 | 0.999767 |
| 333 K | 0.19052 | 0.10166 | 0.02092 | 0.999516 |

RMSE in mmol/g, using a deterministic pressure-group holdout within each isotherm. Sips performs best for CO2 in this split; this is interpolation validation, not an independent experiment or unseen-temperature test. Weak saturation identifiability for O2 (Sips reaches the upper capacity bound at 313 and 333 K) is explicitly reported.

![Experimental isotherms](results/figures/01_experimental_isotherms.png)

![Fitted models](results/figures/02_model_fits.png)

CO2 isosteric heat magnitude: **35.24–43.02 kJ/mol** over 1.368–3.725 mmol/g, estimated by fitting log-pressure against reciprocal temperature at fixed loading. Three temperatures only; no experimental uncertainty bars are supplied.

![Heat of adsorption](results/figures/05_isosteric_heat.png)

Lattice GCMC: mean absolute occupancy error **0.000767**, maximum **0.002448** versus the exact independent-site solution. This is algorithm verification, not experimental validation of molecular force fields.

![GCMC](results/figures/07_gcmc_validation.png)

## Run locally

Python 3.10+ recommended. No GPU or proprietary software needed.

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python run_project.py
python -m unittest discover -s tests -v
jupyter notebook notebooks/Gas_Adsorption_Learning.ipynb
```

The notebook is already executed, includes explanations in English and Chinese and can be rerun top to bottom. Start there to learn; `run_project.py` regenerates all figures and numerical tables offline.

## Methods and limitations

- Source: Jaschik et al. (2020), *Data in Brief*, 30, 105638. DOI: [10.1016/j.dib.2020.105638](https://doi.org/10.1016/j.dib.2020.105638). Tables 1–3 were manually transcribed from an accessible pre-proof rendering because direct file download was blocked. See [data provenance](data/README.md).
- Exact rounded pressure repeats are averaged before splitting; the source combines adsorption and desorption points. Branch-specific hysteresis is not inferred. Positive pressures sorted within each group; every fifth point starting with the third is held out, and zero pressure remains in training. Each pressure group has equal weight; no measurement uncertainty weighting is available.
- Models: Langmuir, Freundlich, Sips; positivity enforced by log parameters, bounded multistart least squares. Residual = prediction minus measurement. Condition numbers and active bounds flag non-identifiability. All plots stay within experimental pressure range.
- Heat: inverse monotone PCHIP of measured log pressures, using only shared positive uptake range; non-increasing points omitted for inversion. Sips inversion provides a sensitivity check, not a second independent experiment. Positive Qst denotes heat released; adsorption enthalpy is approximately negative Qst under assumptions.
- Single-component uptake ratios are **not mixture selectivity**.
- LJ and Coulomb plots use illustrative parameters, not a validated zeolite force field. GCMC uses random-site insertion/deletion with symmetric proposals, 128 independent sites, ideal reservoir activity z=b(T)P, 80,000 trials per replicate, 16,000 burn-in, thinning every 16 trials; 20 blocks estimate sampling error. Three replicate seeds per condition. A hypothetical 20 kJ/mol binding energy and b(313 K)=2 bar^-1 define this pedagogical model; they are not fitted to the experimental data.

## Layout

- `data/raw/`: transcribed source tables; `data/processed/`: pressure-aggregated data and split.
- `src/adsorption.py`: models, optimization, thermodynamics, GCMC and visualization.
- `notebooks/Gas_Adsorption_Learning.ipynb`: bilingual, executed learning sequence.
- `results/figures/` and `results/metrics/`: generated output.
- `Technical_Report.pdf` and `Technical_Report.md`: formatted report, interpretation, derivations and limits.
- `tests/`: reproducible unit checks.

See [Chinese/English learning guide](README_CN_EN.md). Review and reproduce the work yourself before describing it as your own completed project in an interview or CV.
