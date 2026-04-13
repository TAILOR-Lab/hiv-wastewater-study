#!/usr/bin/env python3
"""Pearson correlation plot: community HIV prevalence vs. wastewater reads.

Generates the scatter plot and correlation statistics used for Figure 8 and
Supplemental Figure 5 of the manuscript. Each point represents a single
wastewater catchment. The x-axis encodes standardized community HIV prevalence
(z-score), and the y-axis encodes the mean HIV reads recovered per sample from
wastewater sequencing.

Inputs
------
INPUT_CSV (default: ``correlation_input.csv``) : CSV with at least
    - Reads_per_sample                : mean HIV reads per wastewater sample
    - Standardized_HIV_Rate             : prevalence z-score (preferred), OR
    - Weighted_Mean_Prevalence        : raw weighted prevalence (will be z-scored)

Outputs
-------
- ``correlation_plot.png`` : publication-resolution PNG
- ``correlation_plot.svg`` : vector SVG for figure editing

Statistics reported on the plot: Pearson's r, p-value (with significance
marker), and Fisher z-transformed 95% confidence interval.
"""

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
INPUT_CSV = 'correlation_input.csv'
OUTPUT_PNG = 'correlation_plot.png'
OUTPUT_SVG = 'correlation_plot.svg'

# Analysis mode for the x-axis variable.
# "prevalence_zscore" uses the standardized community prevalence (z-score).
X_ANALYSIS_MODE = 'prevalence_zscore'
X_STANDARDIZE = False
FALLBACK_TO_LEGACY_ZSCORE = True

FIGURE_SIZE = (4, 4)  # width, height in inches
DPI = 300
POINT_SIZE = 60

AXIS_LABEL_SIZE = 11
TICK_LABEL_SIZE = 9
STATS_TEXT_SIZE = 9


# ---------------------------------------------------------------------------
# Variable selection
# ---------------------------------------------------------------------------
def zscore(series: pd.Series) -> pd.Series:
    std = series.std(ddof=0)
    if std == 0 or pd.isna(std):
        raise ValueError('Cannot z-score a variable with zero/undefined variance.')
    return (series - series.mean()) / std


def choose_x_variable(df: pd.DataFrame) -> tuple[pd.Series, str, str]:
    """Select the x-axis variable based on the configured analysis mode."""
    if X_ANALYSIS_MODE == 'prevalence_zscore':
        if 'Standardized_HIV_Rate' in df.columns:
            x = pd.to_numeric(df['Standardized_HIV_Rate'], errors='coerce')
            return (
                x,
                'HIV Prevalence Z-score\n(Standardized Community Prevalence)',
                'HIV prevalence z-score',
            )
        if 'Weighted_Mean_Prevalence' in df.columns:
            x_raw = pd.to_numeric(df['Weighted_Mean_Prevalence'], errors='coerce')
            return (
                zscore(x_raw),
                'HIV Prevalence Z-score\n(Standardized Community Prevalence)',
                'HIV prevalence z-score',
            )
        raise ValueError(
            "prevalence_zscore mode requires either 'Standardized_HIV_Rate' or "
            "'Weighted_Mean_Prevalence'."
        )

    # Alternative mode: estimated people living with HIV (PLWH) in the catchment,
    # derived either directly or from prevalence per 100k * catchment population.
    x_raw = None
    if 'Estimated_PLWH' in df.columns:
        x_raw = pd.to_numeric(df['Estimated_PLWH'], errors='coerce')
    else:
        candidate_pairs = [
            ('Weighted_Mean_Prevalence', 'Total_Estimated_Population'),
            ('Rate_per_100k', 'Total_Estimated_Population'),
            ('HIV_Prevalence_per_100k', 'Total_Estimated_Population'),
            ('Weighted_Mean_Prevalence', 'Catchment_Population'),
            ('Rate_per_100k', 'Catchment_Population'),
            ('HIV_Prevalence_per_100k', 'Catchment_Population'),
        ]
        for prev_col, pop_col in candidate_pairs:
            if prev_col in df.columns and pop_col in df.columns:
                prev = pd.to_numeric(df[prev_col], errors='coerce')
                pop = pd.to_numeric(df[pop_col], errors='coerce')
                x_raw = (prev * pop) / 100000.0
                break

    if x_raw is None:
        if FALLBACK_TO_LEGACY_ZSCORE and 'Standardized_HIV_Rate' in df.columns:
            x = pd.to_numeric(df['Standardized_HIV_Rate'], errors='coerce')
            return (
                x,
                'HIV Prevalence Z-score\n(Standardized Community Prevalence)',
                'HIV prevalence z-score (legacy fallback)',
            )
        raise ValueError(
            "estimated_plwh mode requires either 'Estimated_PLWH' or both "
            "prevalence and population columns (e.g., 'Weighted_Mean_Prevalence' "
            "+ 'Total_Estimated_Population')."
        )

    if X_STANDARDIZE:
        x = zscore(x_raw)
        return (
            x,
            'Estimated PLWH Z-score\n(Standardized Catchment HIV Burden)',
            'estimated PLWH z-score',
        )
    return (
        x_raw,
        'Estimated PLWH in Catchment\n'
        '(Weighted prevalence \u00d7 estimated population / 100,000)',
        'estimated PLWH',
    )


# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------
df = pd.read_csv(INPUT_CSV)

x_series, x_axis_label, x_description = choose_x_variable(df)
y_series = pd.to_numeric(df['Reads_per_sample'], errors='coerce')

valid = x_series.notna() & y_series.notna() & np.isfinite(x_series) & np.isfinite(y_series)
x = x_series[valid].values
y = y_series[valid].values

print(f'Loaded {len(x)} data points from {INPUT_CSV}')
print(f'X variable: {x_description}')


# ---------------------------------------------------------------------------
# Pearson correlation and Fisher z 95% confidence interval
# ---------------------------------------------------------------------------
r, p_value = stats.pearsonr(x, y)

n = len(x)
z = np.arctanh(r)
if n > 3:
    se = 1 / np.sqrt(n - 3)
    z_crit = 1.96
    ci_lower = np.tanh(z - z_crit * se)
    ci_upper = np.tanh(z + z_crit * se)
else:
    ci_lower = np.nan
    ci_upper = np.nan

if p_value < 0.01:
    sig_stars = '**'
elif p_value < 0.05:
    sig_stars = '*'
else:
    sig_stars = 'ns'

print(f"Pearson's r = {r:.4f}")
print(f'P-value = {p_value:.5f} ({sig_stars})')
print(f'95% CI: [{ci_lower:.4f}, {ci_upper:.4f}]')
print(f'n = {n}')


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
sns.set_style('ticks')
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

fig, ax = plt.subplots(figsize=FIGURE_SIZE, dpi=DPI)

ax.scatter(
    x, y,
    s=POINT_SIZE, alpha=0.6, color='#2E86AB',
    edgecolors='black', linewidth=0.5, zorder=3,
)

# Linear regression line.
slope, intercept = np.polyfit(x, y, 1)
x_line = np.linspace(x.min(), x.max(), 100)
y_line = slope * x_line + intercept
ax.plot(
    x_line, y_line,
    color='#A23B72', linewidth=1.5, linestyle='--', zorder=2, alpha=0.8,
)

ax.set_xlabel(x_axis_label, fontsize=AXIS_LABEL_SIZE, fontweight='normal')
ax.set_ylabel(
    'Mean Reads per Sample\n(Total Reads/# Samples Taken)',
    fontsize=AXIS_LABEL_SIZE, fontweight='normal',
)

ax.tick_params(axis='both', labelsize=TICK_LABEL_SIZE)

sns.despine(ax=ax)

stats_text = (
    f"Pearson's r = {r:.4f}\n"
    f'P-value = {p_value:.5f} ({sig_stars})\n'
    f'95% CI: [{ci_lower:.2f}, {ci_upper:.2f}]'
)

ax.text(
    0.05, 0.95, stats_text,
    transform=ax.transAxes,
    fontsize=STATS_TEXT_SIZE,
    verticalalignment='top',
    bbox=dict(
        boxstyle='round', facecolor='white',
        edgecolor='gray', alpha=0.8, linewidth=0.5,
    ),
)

plt.tight_layout()

plt.savefig(OUTPUT_PNG, dpi=DPI, bbox_inches='tight', facecolor='white', edgecolor='none')
print(f'Saved PNG: {OUTPUT_PNG}')

plt.savefig(OUTPUT_SVG, format='svg', bbox_inches='tight', facecolor='white', edgecolor='none')
print(f'Saved SVG: {OUTPUT_SVG}')
