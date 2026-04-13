#!/usr/bin/env python3
"""Compute Cook's distance and influence diagnostics for the correlation regression.

Fits an ordinary least squares (OLS) regression of mean wastewater HIV reads per
sample (``Reads_per_sample``) on the standardized community HIV prevalence
z-score (``Standardized_HIV_Rate``) and reports per-observation influence
statistics.

Inputs
------
CSV file (passed as a command-line argument) with at least the following columns:
    - Reads_per_sample       : mean HIV reads per wastewater sample for a catchment
    - Standardized_HIV_Rate    : standardized community HIV prevalence (z-score)

Outputs
-------
influence_results.csv : one row per input observation, with columns
    - Reads_per_sample
    - Standardized_HIV_Rate
    - Leverage          : diagonal of the hat matrix
    - Std_Residual      : internally studentized residual
    - Cooks_D           : Cook's distance
    - High_Cook_4/n     : Cook's D exceeds the 4/n rule-of-thumb threshold
    - High_Cook_1       : Cook's D exceeds 1

Usage
-----
    python cook_distance.py <input.csv>
"""

import sys

import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant


def main(csv_file):
    df = pd.read_csv(csv_file, sep=',', engine='python')

    y = df['Reads_per_sample']
    X = df['Standardized_HIV_Rate']
    X = add_constant(X)  # add intercept term

    model = OLS(y, X).fit()

    influence = model.get_influence()
    cooks_d = influence.cooks_distance[0]
    leverage = influence.hat_matrix_diag
    std_resid = influence.resid_studentized_internal

    results = pd.DataFrame({
        'Reads_per_sample': y,
        'Standardized_HIV_Rate': df['Standardized_HIV_Rate'],
        'Leverage': leverage,
        'Std_Residual': std_resid,
        'Cooks_D': cooks_d,
    })

    n = len(df)
    results['High_Cook_4/n'] = results['Cooks_D'] > (4 / n)
    results['High_Cook_1'] = results['Cooks_D'] > 1

    out_file = 'influence_results.csv'
    results.to_csv(out_file, index=False)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print('Usage: python cook_distance.py <input.csv>')
    else:
        main(sys.argv[1])
