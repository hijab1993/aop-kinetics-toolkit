# aop-kinetics-toolkit

Open, dependency-free tools for **HPLC calibration** and **pseudo-first-order kinetics** in advanced oxidation process (AOP) research, such as the degradation of organic micropollutants (for example, bisphenol A) by catalytically activated peroxymonosulfate (PMS) or peracetic acid (PAA).

Kinetic analysis in AOP studies is often done in private spreadsheets, which makes results hard to reproduce and compare. This toolkit provides a small, transparent, scriptable workflow that anyone can run and check.

## Features

- Linear HPLC calibration with slope, intercept, R², and LOD/LOQ (ICH Q2, residual-SD method)
- Conversion of peak areas to concentrations
- Pseudo-first-order fitting, ln(C₀/Cₜ) = k_obs·t, with R², half-life and removal efficiency
- Synergy factor of combined systems, S = k_combined / Σ k_single
- Plain CSV input, no installation beyond Python 3

## Quick start

```bash
python aop_kinetics.py calibrate calibration_example.csv
python aop_kinetics.py fit kinetics_example.csv
python aop_kinetics.py synergy --k-combined 0.050 --k-single 0.006 0.004
```

If your kinetics file contains peak areas instead of concentrations, pass your calibration line:

```bash
python aop_kinetics.py fit my_run.csv --slope 4005 --intercept 12
```

## Input format

**Calibration CSV**

| conc_mg_L | peak_area |
|-----------|-----------|
| 0.5       | 2010      |
| 1         | 4035      |

**Kinetics CSV** (use either `conc_mg_L` or `peak_area`)

| time_min | conc_mg_L |
|----------|-----------|
| 0        | 20.00     |
| 5        | 15.71     |

The first row is taken as C₀.

## Methods

| Quantity | Equation |
|---|---|
| Calibration | A = S·C + b (ordinary least squares) |
| Limit of detection | LOD = 3.3·σ / S |
| Limit of quantification | LOQ = 10·σ / S |
| Pseudo-first-order rate constant | ln(C₀/Cₜ) = k_obs·t (fitted through the origin) |
| Half-life | t½ = ln 2 / k_obs |
| Removal efficiency | R = (1 − Cₜ/C₀) × 100 % |
| Synergy factor | S = k_combined / Σ k_single |

σ is the residual standard deviation of the calibration regression.

## Example data

`calibration_example.csv` and `kinetics_example.csv` contain **synthetic** data for demonstration only; they are not experimental results.

## Roadmap

- Plotting of calibration curves and kinetic profiles
- Second-order and Langmuir–Hinshelwood models
- Batch processing of multiple runs and catalysts
- Unit tests and packaging for PyPI

## Background

Developed as part of MSc research at King Saud University on Fe–Mn bimetallic date seed biochar catalysts for bisphenol A removal by PAA and PMS activation.

## License

MIT
