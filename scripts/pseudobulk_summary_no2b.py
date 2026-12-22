"""Pseudobulk GMP-Cor (Reviewer #3, comment 8): median and spread without sample_2b.

No GMP-Cor is recomputed. Reads the per-sample, per-draw values of the 2026-12-16 run
(20 draws per sample, p/N = 2), drops 'reg3 (2b)' and summarises the rest.
Spread = IQR and range over draws. Condition rows pool the draws of all samples of the
condition, so their spread contains the difference between samples.

Output: results/pseudobulk_gmp_cor/raw/pseudobulk_gmp_cor_20261216_150151_no2b_summary.{csv,txt}
"""
import os

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, 'results', 'pseudobulk_gmp_cor', 'raw', 'pseudobulk_gmp_cor_20261216_150151.csv')
EXCLUDE = 'reg3 (2b)'


def summarise(d, by):
    g = d.groupby(by).gmp_cor
    return pd.DataFrame(dict(n_values=g.size(), median=g.median(), q25=g.quantile(.25), q75=g.quantile(.75),
                             min=g.min(), max=g.max(), mean=g.mean(), sd=g.std())).round(3).reset_index()


d = pd.read_csv(SRC)
assert EXCLUDE in set(d.dataset)
d = d[d.dataset != EXCLUDE]
cond = summarise(d, ['condition', 'arm', 'm'])
cond.insert(1, 'dataset', 'ALL')
samp = summarise(d, ['condition', 'dataset', 'arm', 'm'])
base = SRC[:-4] + '_no2b_summary'
pd.concat([cond, samp]).to_csv(base + '.csv', index=False)
with open(base + '.txt', 'w') as f:
    f.write(f'source: {os.path.relpath(SRC, ROOT)}\nexcluded: {EXCLUDE}\nsamples: '
            f'{d.groupby("condition").dataset.unique().apply(list).to_dict()}\n\nBy condition\n{cond.to_string(index=False)}'
            f'\n\nBy sample\n{samp.to_string(index=False)}\n')
print('wrote', base)
