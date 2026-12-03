"""Plot candidate-set exclusivity from the same gene-level calls as Figure 1."""
from pathlib import Path
import hashlib
import json
import os

ROOT = Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR', str(ROOT/'.mplconfig'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

SOURCE = ROOT/'source_tables/pseudotime_full.parquet'
data = pd.read_parquet(SOURCE)
original_order = pd.read_csv(ROOT/'source_tables/methods.csv').method.tolist()
methods = original_order
display_methods = [m for m in methods if m not in ['H', 'H_score_v1', 'airpart_day']]
assert len(methods) == 19 and len(display_methods) == 17
calls = data.pivot(index='gene_id', columns='method', values='candidate')
assert calls.shape == (2707, 19)
all_support = calls.sum(axis=1)
calls = calls[methods]
support = calls.sum(axis=1)
names = {'airpart_day':'airpart', 'daesc_bb_linear':'DAESC-BB linear',
         'daesc_bb_spline':'DAESC-BB spline', 'daesc_mix_linear':'DAESC-Mix linear',
         'daesc_mix_spline':'DAESC-Mix spline', 'scdali_linear':'scDALI linear',
         'scdali_rbf':'scDALI RBF'}
records = []
previous = pd.read_csv(ROOT/'plotted_candidate_counts.csv').set_index('method')
for method in display_methods:
    selected = calls[method]
    total = int(selected.sum())
    exclusive = int((selected & support.eq(1)).sum())
    shared = int((selected & support.ge(2)).sum())
    assert total == previous.loc[method, 'candidate_count']
    assert exclusive + shared == total
    # Hidden methods remain in support: only their displayed bars are removed.
    assert exclusive == int((selected & all_support.eq(1)).sum())
    records.append(dict(method=method, label=names.get(method, method),
        candidates=total, exclusive=exclusive, shared=shared,
        exclusive_percent=100*exclusive/total, shared_percent=100*shared/total))
table = pd.DataFrame(records).sort_values('shared_percent', ascending=False, kind='stable').reset_index(drop=True)
assert np.allclose(table.exclusive_percent + table.shared_percent, 100)
assert table.shared_percent.is_monotonic_decreasing

plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11,
    'axes.spines.top':False, 'axes.spines.right':False, 'pdf.fonttype':42})
RED = '#d73027'
BLUE = '#2166ac'
fig, ax = plt.subplots(figsize=(12, 9.3))
fig.subplots_adjust(left=.23, right=.98, top=.84, bottom=.09)
y = np.arange(len(table))
ax.barh(y, table.exclusive_percent, color=RED, height=.72, label='Exclusive genes')
ax.barh(y, table.shared_percent, left=table.exclusive_percent,
        color=BLUE, height=.72, label='Shared genes')
ax.set_yticks(y, table.label)
ax.set_ylim(len(table)-.45, -.65)
ax.set_xlim(0, 128)
ax.set_xticks([0, 25, 50, 75, 100])
ax.xaxis.set_major_formatter(PercentFormatter(100, decimals=0))
ax.set_xlabel('Percentage of candidate genes')
ax.spines['bottom'].set_bounds(0, 100)
ax.set_axisbelow(True)
for x in [25, 50, 75, 100]:
    ax.axvline(x, color='#e6e6e6', lw=.7, zorder=0)
ax.legend(loc='lower left', bbox_to_anchor=(0, 1.025), ncol=2,
          frameon=False, fontsize=11)
ax.text(107, -1, 'Exclusive', color=RED, ha='center', va='bottom', fontsize=10)
ax.text(121, -1, 'Shared', color=BLUE, ha='center', va='bottom', fontsize=10)
for i, row in table.iterrows():
    ax.text(107, i, f'{row.exclusive_percent:.2f}%', color=RED,
            ha='center', va='center', fontsize=10)
    ax.text(121, i, f'{row.shared_percent:.2f}%', color=BLUE,
            ha='center', va='center', fontsize=10)
fig.suptitle('Exclusive and shared candidate genes', x=.23, ha='left',
             y=.975, fontsize=18, fontweight='bold')
stem = '01C_exclusive_shared_candidates'
for suffix in ['png', 'pdf']:
    fig.savefig(ROOT/(stem+'.'+suffix), dpi=300, facecolor='white',
                bbox_inches='tight', pad_inches=.16)
plt.close(fig)
table.to_csv(ROOT/'plotted_exclusive_shared.csv', index=False)
audit = dict(source=str(SOURCE), source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    BH_q=.05, frozen_gene_universe=2707, methods_in_calculation=19, methods_displayed=17,
    hidden_methods=['H_score_v1','airpart_day'], hidden_methods_in_calculation=True,
    exclusivity='Selected by this method and no other of the 18 methods, including hidden H and airpart.',
    shared='Selected by this method and at least one other method, including hidden H and airpart.',
    denominator='Candidate count of each method, not the 2707-gene universe.',
    hidden_bars_change_counts=False, order='Shared percentage descending; original method order for exact ties.',
    red='Exclusive, left', blue='Shared, right', subtitle=False, footer=False,
    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(ROOT/'exclusive_shared_manifest.json').write_text(json.dumps(audit, indent=2)+'\n')
print(table[['label','candidates','exclusive','shared','exclusive_percent','shared_percent']].to_string(index=False))
print('Saved', ROOT/(stem+'.png'))
