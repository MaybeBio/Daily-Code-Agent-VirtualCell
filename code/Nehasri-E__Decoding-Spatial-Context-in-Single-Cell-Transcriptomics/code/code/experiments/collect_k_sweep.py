"""All methods, all three datasets, every k: plain JS (k=5..100) and fair within-type JS (k=10/30/50).
Reads the saved result tables; writes figs + a combined CSV. Run from anywhere."""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 14, 'axes.titlesize': 15, 'legend.fontsize': 12})
from pathlib import Path
R = Path(__file__).resolve().parents[1] / 'results'; OUT = R / 'k_all'; OUT.mkdir(exist_ok=True)
DS = {'MERFISH': ('core_class', 'merfish'), 'Xenium': ('xenium_core_class', 'xenium'), 'CosMx': ('cosmx_core_class', 'cosmx')}
NEW = ['gf_stagate', 'graphst_novae_cellplm']
FM = ['Nicheformer', 'Geneformer', 'UCE', 'scGPT', 'scGPT-spatial', 'CellPLM']
BASE = ['PCA-HVG', 'scVI']
POS = ['Novae', 'BANKSY-0.8', 'STAGATE', 'GraphST', 'Positive control']
CTRL = ['Oracle (type only)', 'Random', 'Random same-type', 'Nearest same-type on tissue']
COL = {'Nicheformer': '#d95f02', 'Geneformer': '#e6ab02', 'UCE': '#a6761d', 'scGPT': '#f28e2b', 'scGPT-spatial': '#c44e52', 'CellPLM': '#8c564b',
       'PCA-HVG': '#1f77b4', 'scVI': '#17becf', 'Novae': '#1b9e77', 'BANKSY-0.8': '#66a61e', 'STAGATE': '#2ca02c', 'GraphST': '#7fc97f',
       'Positive control': '#006d2c', 'Oracle (type only)': '#000000', 'Random': '#888888', 'Random same-type': '#888888', 'Nearest same-type on tissue': '#000000'}
LAB = {'PCA-HVG': 'PCA', 'BANKSY-0.8': 'BANKSY', 'Oracle (type only)': 'Type-only oracle', 'Nearest same-type on tissue': 'Nearest same-type (best possible)'}
KEEP = FM + BASE + POS + CTRL

def wavg(df, val):
    df = df[df.method.isin(KEEP)]
    return df.groupby(['method', 'k']).apply(lambda g: np.average(g[val], weights=g['n'])).rename(val).reset_index()

def style(m):
    if m in FM: return dict(color=COL[m], lw=1.6, marker='o', ms=3)
    if m in BASE: return dict(color=COL[m], lw=2.2, marker='s', ms=3)
    if m in POS: return dict(color=COL[m], lw=1.8, marker='^', ms=3)
    return dict(color=COL[m], lw=1.4, ls='--')

rows = []
fig, ax = plt.subplots(2, 3, figsize=(13, 8))
for j, (name, (core, ex)) in enumerate(DS.items()):
    plain = [pd.read_csv(R / core / 'k_sweep.csv')] + ([pd.read_csv(R / 'a4_banksy_class' / 'k_sweep.csv').query("method == 'BANKSY-0.8'")] if ex == 'merfish' else []) + [pd.read_csv(R / 'new_models' / t / ex / 'core' / 'k_sweep.csv') for t in NEW]
    p = wavg(pd.concat(plain), 'js_mean').drop_duplicates(['method', 'k'])
    within = [pd.read_csv(R / 'extra_tests' / ex / 'within_type_k.csv')] + [pd.read_csv(R / 'new_models' / t / ex / 'extra1' / 'within_type_k.csv') for t in NEW]
    w = wavg(pd.concat(within), 'js_within_type').drop_duplicates(['method', 'k'])
    for d, val, a in [(p, 'js_mean', ax[0, j]), (w, 'js_within_type', ax[1, j])]:
        for m in KEEP:
            s = d[d.method == m].sort_values('k')
            if len(s) == 0: continue
            a.plot(s.k, s[val], label=LAB.get(m, m), **style(m))
            for _, r in s.iterrows(): rows.append(dict(dataset=name, test='plain JS' if val == 'js_mean' else 'within-type JS', method=LAB.get(m, m), k=int(r.k), js=round(r[val], 4)))
        a.axvline(30, color='#bbbbbb', lw=0.8, zorder=0)
        a.grid(alpha=0.25); a.set_xlabel('k')
    ax[0, j].set_title(f'{name}: plain JS', fontsize=15); ax[1, j].set_title(f'{name}: fair within-type JS', fontsize=15)
    ax[1, j].set_xticks([10, 30, 50])
ax[0, 0].set_ylabel('JS (lower = better)'); ax[1, 0].set_ylabel('within-type JS (lower = better)')
h, l = [], []
for a in ax.flat:
    for hh, ll in zip(*a.get_legend_handles_labels()):
        if ll not in l: h.append(hh); l.append(ll)
fig.legend(h, l, loc='lower center', ncol=6, fontsize=12, frameon=False)
fig.tight_layout(rect=(0, 0.13, 1, 1))
fig.savefig(OUT / 'fig_k_all.pdf'); fig.savefig(OUT / 'fig_k_all.png', dpi=200)
pd.DataFrame(rows).to_csv(OUT / 'k_all_long.csv', index=False)
t = pd.DataFrame(rows).pivot_table(index=['dataset', 'test', 'method'], columns='k', values='js')
t.to_csv(OUT / 'k_all_table.csv'); print(t.round(3).to_string())
