import pandas as pd
from pathlib import Path
import numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt

# Load the first Excel/CSV file found in the same folder as this script
script_dir = Path(__file__).resolve().parent
candidates = list(script_dir.glob('*.xlsx')) + list(script_dir.glob('*.xls')) + list(script_dir.glob('*.csv'))
if not candidates:
    raise FileNotFoundError(f"No Excel/CSV file found in {script_dir}")

file_path = candidates[0]
if file_path.suffix.lower() == '.csv':
    df = pd.read_csv(file_path, header=1)
else:
    df = pd.read_excel(file_path, header=1)

# Auto-detect gene column
possible_names = {'gene symbol', 'gene_symbol', 'genesymbol', 'gene', 'gene_name', 'symbol', 'gene name'}
gene_col = None
for col in df.columns:
    if col.lower().strip() in possible_names:
        gene_col = col
        break
if gene_col is None:
    for col in df.columns:
        if 'gene' in col.lower():
            gene_col = col
            break
if gene_col is None:
    raise KeyError(f"Could not find a gene column in {file_path.name}. Columns: {list(df.columns)}")

df_filtered = df.copy()

# Normalize gene column immediately to avoid whitespace issues
df_filtered[gene_col] = df_filtered[gene_col].astype(str).str.strip()

# Define Sample Groups
ctrl_cols = ["B6CTRL1", "B6CTRL2", "B6CTRL3", "B6CTRL4", "B6CTRL5"]
tet_cols  = ["TETRAMER_1", "TETRAMER_2", "TETRAMER_3"]

ctrl_present = [c for c in ctrl_cols if c in df_filtered.columns]
tet_present  = [c for c in tet_cols  if c in df_filtered.columns]
if not ctrl_present or not tet_present:
    raise KeyError(f"Sample columns missing. Found ctrl: {ctrl_present}, tet: {tet_present}")

# Mean expression per group
df_filtered['mean_CTRL'] = df_filtered[ctrl_present].apply(pd.to_numeric, errors='coerce').mean(axis=1)
df_filtered['mean_TET']  = df_filtered[tet_present].apply(pd.to_numeric, errors='coerce').mean(axis=1)

# Detectability filter
df_filtered['detectable'] = (df_filtered['mean_CTRL'] > 1) | (df_filtered['mean_TET'] > 1)
df_filtered = df_filtered[df_filtered['detectable']].copy()

# Fold Change
df_filtered['Fold_Change'] = df_filtered['mean_TET'] / df_filtered['mean_CTRL']
df_filtered['log2FC'] = np.log2(df_filtered['Fold_Change'].replace(0, np.nan))

# T-test and BH correction on genes of interest only
genes_of_interest = ['Cd4', 'Notch1', 'Thy1', 'Tlr4', 'Nod2', 'Gapdh', 'Oaz1', 'Tbp']

mask_goi = df_filtered[gene_col].str.lower().isin([g.lower() for g in genes_of_interest])
df_filtered = df_filtered[mask_goi].copy()
if len(df_filtered) != len(genes_of_interest):
    raise ValueError(f"Expected {len(genes_of_interest)} gene rows, found {len(df_filtered)}: "
                     f"{sorted(df_filtered[gene_col])}")

p_values = []
for idx in df_filtered.index:
    ctrl_values = df_filtered.loc[idx, ctrl_present].astype(float).values
    tet_values  = df_filtered.loc[idx, tet_present].astype(float).values
    _, p_val = ttest_ind(tet_values, ctrl_values, nan_policy='omit', equal_var=False)
    p_values.append(p_val)
df_filtered['p_value'] = p_values

reject, pvals_corrected, _, _ = multipletests(df_filtered['p_value'], alpha=0.05, method='fdr_bh')
df_filtered['p_adj']       = pvals_corrected
df_filtered['significant'] = reject

# Print results for genes of interest only
mask = df_filtered[gene_col].str.lower().isin([g.lower() for g in genes_of_interest])
print("Data analysis complete. Results for genes of interest:")
print(df_filtered.loc[mask, [gene_col, 'mean_CTRL', 'mean_TET', 'Fold_Change', 'log2FC', 'p_value', 'p_adj', 'significant']].to_string())

# Save full results
df_filtered.to_excel("thymus_gene_analysis_results.xlsx", index=False)
print(f"Loaded: {file_path.name}")

# ── PLOTTING (Figure 1) ─────────────────────────────────────────────────────
# One small bar graph per gene (each with its own y-axis): bars = group means,
# error bars = standard deviation, points = individual samples, * = BH-adjusted p < 0.05.
import matplotlib.ticker as mticker

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13,
                     "axes.spines.top": False, "axes.spines.right": False})
candidate_genes = ['Cd4', 'Notch1', 'Thy1', 'Tlr4', 'Nod2']
reference_genes = ['Gapdh', 'Oaz1', 'Tbp']
groups = [('Control', ctrl_present, '#7F9FC8', None, 'none'),
          ('SFB-specific', tet_present, '#D9824A', '///', 'black')]
rng = np.random.default_rng(1)  # fixed seed so the jittered points are reproducible


def k_format(value, _):
    return f'{value / 1000:g}k' if value >= 1000 else f'{value:g}'


def draw_gene(ax, gene):
    row = df_filtered[df_filtered[gene_col].str.lower() == gene.lower()].iloc[0]
    tops = []
    for i, (label, cols, color, hatch, edge) in enumerate(groups):
        values = row[cols].astype(float).values
        mean, sd = values.mean(), values.std(ddof=1)
        ax.bar(i, mean, width=0.62, color=color, hatch=hatch, edgecolor=edge, linewidth=0.6, zorder=1)
        ax.errorbar(i, mean, yerr=sd, color='black', lw=1.0, capsize=3.5, capthick=1.0, zorder=3)
        ax.scatter(i + rng.uniform(-0.13, 0.13, len(values)), values, s=18, color='black',
                   alpha=0.8, linewidths=0, zorder=4)
        tops += [values.max(), mean + sd]
    top = max(tops)
    if row['significant']:
        y = top * 1.08
        ax.plot([0, 0, 1, 1], [y * 0.98, y, y, y * 0.98], color='black', lw=1.0)
        ax.text(0.5, y, '*', ha='center', va='bottom', fontsize=16)
        ax.set_ylim(0, top * 1.30)
    else:
        ax.set_ylim(0, top * 1.10)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([g[0] for g in groups], rotation=35, ha='right', rotation_mode='anchor', fontsize=12)
    ax.set_xlim(-0.6, 1.6)
    ax.set_title(gene, fontstyle='italic', fontsize=14)  # mouse gene symbol, e.g. Cd4 (not cd4)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(k_format))
    ax.yaxis.set_major_locator(mticker.MaxNLocator(4))
    ax.tick_params(labelsize=12)


fig = plt.figure(figsize=(10, 7.6))
grid = fig.add_gridspec(2, 5, hspace=0.9, wspace=0.65)
axes_a = [fig.add_subplot(grid[0, i]) for i in range(len(candidate_genes))]
axes_b = [fig.add_subplot(grid[1, i]) for i in range(len(reference_genes))]
for ax, gene in zip(axes_a, candidate_genes):
    draw_gene(ax, gene)
for ax, gene in zip(axes_b, reference_genes):
    draw_gene(ax, gene)
for axes, letter, heading in ((axes_a, 'A', 'Candidate genes'), (axes_b, 'B', 'Housekeeping (reference) genes')):
    axes[0].set_ylabel('Normalized counts', fontsize=14)
    pos = axes[0].get_position()
    fig.text(pos.x0 - 0.075, pos.y1 + 0.03, letter, fontsize=15, fontweight='bold')
    fig.text(pos.x0 - 0.005, pos.y1 + 0.06, heading, fontsize=14)
# No title inside the image: the caption carries the figure title.
fig_path = script_dir / 'thymus_gene_plot.png'
fig.savefig(fig_path, dpi=300, bbox_inches='tight')
plt.close(fig)
print(f"Saved plot to: {fig_path}")
