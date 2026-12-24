"""Per-cell statistics of the matrices that are not in this repository (MGH66 BacDrop, PC9).

Used by dataset_overview_table.py. Reads the raw count files from the neighbouring folders, applies the
published cell and gene selection, and stores only the summary values.

Run from anywhere:  python scripts/dataset_overview_external_stats.py   (about 15 s, 12 processes)
Output: results/dataset_overview/external_cell_stats.csv
"""
import json
import os
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore', category=DeprecationWarning)  # np.fromstring text mode

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.dirname(os.path.dirname(ROOT))
MGH = os.path.join(DOCS, 'Projects', 'rnaseq_correlations', 'data', 'deborah_data', 'MGH66_Abx3_P1_align2._CDS.tsv')
PC9 = os.path.join(DOCS, 'Cancer_single_cell', 'sample_data')
MGH_LOG = os.path.join(ROOT, 'results', 'subsampling_experimental', 'logs', 'bacdrop_subsampling_20261220_131127.json')
MARKERS = os.path.join(ROOT, 'pc9_data', 'marker_genes_pc9.csv')
OUT = os.path.join(ROOT, 'results', 'dataset_overview', 'external_cell_stats.csv')
MGH_MIN_UMI = 30       # cell pool of the subsampling analysis
PC9_TOP = 400          # marker genes per cluster; cells = panel genes / 2
PC9_SAMPLES = [f'14_rep{r}_{lev}' for r in (1, 2) for lev in ('low', 'med', 'high')]
WORKERS = 12


def summary(name, m):
    g, u = (m > 0).sum(1), m.sum(1)
    return dict(dataset=name, cells=m.shape[0], genes=m.shape[1], g_mean=g.mean(), g_med=np.median(g),
                u_mean=u.mean(), u_med=np.median(u), nz=(m > 0).mean())


def mgh_rows(span):
    """Genes (rows) starting inside a byte range, stored as (gene, n_barcodes, index, count)."""
    out = []
    with open(MGH, 'rb') as f:
        f.seek(span[0] - 1)
        f.readline()
        while f.tell() < span[1]:
            gene, counts = f.readline().split(b'\t', 1)
            v = np.fromstring(counts, sep='\t', dtype=np.int32)
            i = np.nonzero(v)[0]
            out.append((gene.decode(), len(v), i, v[i]))
    return out


def mgh66(pool):
    with open(MGH, 'rb') as f:
        head = f.readline()
    n = len(head.rstrip().split(b'\t')) - 1
    edges = np.linspace(len(head), os.path.getsize(MGH), WORKERS + 1).astype(np.int64)
    rows = [r for part in pool.map(mgh_rows, list(zip(edges[:-1], edges[1:]))) for r in part]
    assert all(r[1] == n for r in rows)
    total = np.zeros(n, np.int64)
    for _, _, i, v in rows:
        total[i] += v
    keep = total >= MGH_MIN_UMI
    pos = np.cumsum(keep) - 1
    with open(MGH_LOG) as f:
        panel = set(map(str, json.load(f)['genes']))
    m = np.zeros((keep.sum(), len(panel)), np.int32)
    sel = [r for r in rows if r[0] in panel]
    assert len(sel) == len(panel)
    for j, (_, _, i, v) in enumerate(sel):
        k = keep[i]
        m[pos[i[k]], j] = v[k]
    return summary('MGH66', m)


def pc9(sample):
    """Same selection as cancer_pc9_correlation_analysis.py: marker panel, cells with the most total UMIs."""
    mk = pd.read_csv(MARKERS)
    panel = set()
    for grp in (0, 2):
        panel |= set(mk[mk['group'] == grp].sort_values('scores', ascending=False)['names'].head(PC9_TOP))
    total, sub = [], []
    with open(os.path.join(PC9, sample + '.csv')) as f:
        cols = np.array(f.readline().rstrip('\n').split(',')[1:])
        j = np.flatnonzero(np.isin(cols, list(panel)))
        for line in f:
            v = np.fromstring(line.split(',', 1)[1], sep=',')
            assert len(v) == len(cols)
            total.append(v.sum())
            sub.append(v[j])
    best = pd.Series(total).sort_values(ascending=False).index[:len(j) // 2]
    return summary(sample, np.array(sub)[best])


if __name__ == '__main__':
    with Pool(WORKERS) as p:
        later = p.map_async(pc9, PC9_SAMPLES, chunksize=1)
        res = pd.DataFrame([mgh66(p)] + later.get())
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    res.to_csv(OUT, index=False)
    print(res.to_string(index=False))
    print('wrote', OUT)
