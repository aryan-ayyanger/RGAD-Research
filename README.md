# Resolution-Guided Active Diagnosability (RGAD)

Research code and computational results for the RGAD framework.

Author: Aryan Ayyanger

## Repository structure

- R/: Two-tank simulation and empirical analysis.
- python/: Monte Carlo validation, robustness analysis
  and interactive simulation.
- results/: Numerical results and verification logs.

## Requirements

R with the readxl package and Python with the
dependencies listed in requirements.txt.

## Reproducing the analysis

Run the following commands from the repository root:

Rscript --vanilla R/simulation_final.R

pip install -r requirements.txt

python python/rgad_validation.py

python python/rgad_extended.py

## Empirical dataset

The empirical analysis uses the InTaSet dataset.

https://doi.org/10.5281/zenodo.17652851

Download InTaSet.zip and place it in the data directory.

Rscript --vanilla R/empirical.R

## Interactive laboratory

https://rgad-laboratory.streamlit.app/

## Verification

The corrected R simulation replay completed successfully.
Key numerical intervention results and empirical results
were reproduced.

The simulation replay retains exploratory calculations.
Superseded diagnostic tests were excluded.

## AI assistance

Generative AI assisted with mathematical framework
development, implementation, debugging, analysis and
manuscript drafting. The author is responsible for
reviewing and verifying the research.

