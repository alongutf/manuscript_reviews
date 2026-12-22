"""Draft supplementary figure: what the leading eigenvectors contain.

A  Sign-resolved GO enrichment of modes 1-5 of the samples with >= 1 enriched term, GO terms grouped into
   program families; strip on top = eigenvalue relative to the scrambled threshold.
B  Mode 1 vs mode 4 loadings of the exponential sample of McNulty et al.
C  Number of genes with eigenvalue-weighted loading score s_i > 1e-3.

Reads (nothing is re-enriched here):
  results/eigenvector_analysis/go_signed_{pos,neg}/*.csv, go_signed_comparison.csv
  results/eigenvector_analysis/weighted_loading/scores/*.csv
  data_for_paper/adam_matrix_filtered2.csv, metadata/regulondb_sigma38_regulon.txt
Writes:
  scripts/supplementary_figures/figure_s_eigenvector.pdf, *_preview.png
  results/eigenvector_analysis/eigenvector_go_table.csv      every significant GO term
  results/eigenvector_analysis/eigenvector_figure_stats.txt  numbers used in the legend

sample_2b_filtered is a regulated sample (Reg-Arrest 1; older files label it 'exp') and is
included. adam_matrix_filtered (superset of
adam_matrix_filtered2) and the two Ma et al. samples are not part of the analysis in
Supplementary Note 3.
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, _REPO)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy import stats

import src.analysis_functions as af

EIG = os.path.join(_REPO, 'results', 'eigenvector_analysis')
FS = 7
plt.rcParams.update({'font.size': FS, 'pdf.fonttype': 42, 'axes.linewidth': .6,
                     'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans']})
REG, DIS = 'steelblue', '#E07B54'          # as in Fig. 3
LEAD = LinearSegmentedColormap.from_list('lead', ['#d5ecd3', '#5aae61', '#00441b'])
OPP = LinearSegmentedColormap.from_list('opp', ['#e7d4e8', '#9970ab', '#40004b'])
VMAX = 20                                  # -log10 FDR at which the colour saturates

# file, label (as in Extended Data Fig. S3), group
SAMPLES = [
    ('adam_matrix_filtered2', 'Exp.\n(McNulty)', 'r'), ('Expira_biorep_t0A_filtered', 'Exp. 1', 'r'),
    ('sample_2b_filtered', 'Reg-Arr.\n1', 'r'), ('sample_13b_filtered', 'Reg-Arr.\n2A', 'r'), ('sample_15b_filtered', 'Reg-Arr.\n2B', 'r'),
    ('VapC_biorep_t2A_filtered', 'VapC\n2h', 'r'), ('VapC_biorep_t5A_filtered', 'VapC\n5h A', 'r'),
    ('VapC_biorep_t5B_filtered', 'VapC\n5h B', 'r'),
    ('VapC_biorep_tONA_filtered', 'VapC\n24h', 'd'), ('SHX_biorep2A', 'Dis-Arr.\n1A', 'd'),
    ('SHX_biorep2B', 'Dis-Arr.\n1B', 'd'), ('SHX_biorep4A', 'Dis-Arr.\n2', 'd'),
    ('SHX_biorep6A', 'Dis-Arr.\n3', 'd'), ('sample_13a_filtered', 'Dis-Arr.\n4A', 'd'),
    ('sample_15a_filtered', 'Dis-Arr.\n4B', 'd')]

FAMILY = {
    'Translation, ribosome': ['translation', 'cytoplasmic translation', 'ribosomal large subunit assembly',
        'ribosomal small subunit assembly', 'regulation of translation', 'negative regulation of translation',
        'ribosome biogenesis', 'ribosome assembly', 'translational elongation', 'maintenance of translational fidelity'],
    'Transcription': ['transcription antitermination', 'DNA-templated transcription termination',
        'regulation of DNA-templated transcription elongation', 'DNA-templated transcription initiation',
        'regulation of DNA-templated transcription initiation', 'negative regulation of DNA-templated transcription',
        'regulation of gene expression'],
    'Stress response': ['response to heat', 'response to cold', 'regulation of cellular response to stress'],
    'Motility, chemotaxis': ['bacterial-type flagellum-dependent cell motility', 'chemotaxis',
        'archaeal or bacterial-type flagellum-dependent cell motility',
        'bacterial-type flagellum-dependent swarming motility', 'bacterial-type flagellum organization',
        'bacterial-type flagellum assembly', 'cell motility', 'regulation of chemotaxis',
        'regulation of bacterial-type flagellum-dependent cell motility', 'signal transduction'],
    'Nucleotide biosynthesis': ['pyrimidine nucleotide biosynthetic process',
        "'de novo' pyrimidine nucleobase biosynthetic process", "'de novo' UMP biosynthetic process",
        'pyrimidine nucleobase biosynthetic process'],
    'Amino acid biosynthesis': ['L-arginine biosynthetic process', 'arginine biosynthetic process via ornithine',
        'amino acid biosynthetic process', 'L-leucine biosynthetic process'],
    'LPS biosynthesis': ['lipopolysaccharide biosynthetic process'],
    'Carbon, energy metabolism': ['glycolytic process', 'pyruvate metabolic process', 'pyruvate catabolic process',
        'galactitol metabolic process', 'proton motive force-driven plasma membrane ATP synthesis',
        'proton motive force-driven ATP synthesis', 'ATP biosynthetic process'],
    'Other': ['response to antibiotic', 'fatty acid biosynthetic process', 'submerged biofilm formation',
        'intracellular protein transmembrane transport', 'intracellular protein transport'],
}
T2F = {t: f for f, ts in FAMILY.items() for t in ts}
FAMS = list(FAMILY)

comp = pd.read_csv(os.path.join(EIG, 'go_signed_comparison.csv'))
comp['s'] = comp.file_name.str[:-4]
comp = comp.set_index(['s', 'mode'])

# ---- collect all significant terms --------------------------------------------------
rows = []
for s, lab, grp in SAMPLES:
    for k in range(1, 6):
        poles = {}
        for side in ('pos', 'neg'):
            p = os.path.join(EIG, f'go_signed_{side}', f'{s}_mode{k}.csv')
            if os.path.exists(p):
                poles[side] = pd.read_csv(p)
        # eigenvector sign is arbitrary: each mode is oriented so that its most significant term
        # has positive loading (NOT the pos/neg convention of the go_signed_* folders)
        order = sorted(poles, key=lambda x: poles[x].FDR.min())
        for i, side in enumerate(order):
            for _, r in poles[side].iterrows():
                rows.append(dict(sample=lab.replace('\n', ' '), file=s, group={'r': 'regulated', 'd': 'disrupted'}[grp],
                                 mode=k, eigenvalue=comp.loc[(s, k), 'eigenvalue'],
                                 lambda_scr=comp.loc[(s, k), 'threshold_scr'],
                                 loading=['positive', 'negative'][i], program=T2F[r.Term], GO_ID=r.GO_ID, term=r.Term, FDR=r.FDR,
                                 genes_in_set=r.Ratio_in_study, genes_in_panel=r.Ratio_in_pop))
T = pd.DataFrame(rows)
T.to_csv(os.path.join(EIG, 'eigenvector_go_table.csv'), index=False)

# ---- figure -------------------------------------------------------------------------
fig = plt.figure(figsize=(7.2, 5.6))
axE = fig.add_axes([.185, .855, .80, .085])
axA = fig.add_axes([.185, .50, .80, .30])
GAP = 1.0
# panel A shows only samples with at least one enriched term; panel C uses all SAMPLES
SHOWN = [q for q in SAMPLES if q[0] in set(T.file)]
x0 = [i * (5 + GAP) + (GAP if SHOWN[i][2] == 'd' else 0) for i in range(len(SHOWN))]
norm = Normalize(0, VMAX)
for i, (s, lab, grp) in enumerate(SHOWN):
    c = REG if grp == 'r' else DIS
    for k in range(1, 6):
        x = x0[i] + k - 1
        rel = comp.loc[(s, k), 'eigenvalue'] / comp.loc[(s, k), 'threshold_scr']
        axE.bar(x + .5, rel, width=.8, color=c if rel > 1 else '#bdbdbd')
        for j, f in enumerate(FAMS):
            axA.add_patch(Rectangle((x, j), 1, 1, fc='#f4f4f4', ec='white', lw=.5))
            q = T[(T.file == s) & (T['mode'] == k) & (T.program == f)]
            if len(q):
                # one colour per cell: sign and FDR of the most significant term. Only McNulty mode 3,
                # amino acid biosynthesis, is enriched at both signs (both are in the GO table)
                top = q.loc[q.FDR.idxmin()]
                cm = LEAD if top.loading == 'positive' else OPP
                axA.add_patch(Rectangle((x, j), 1, 1, fc=cm(norm(-np.log10(top.FDR))), ec='white', lw=.5))
    axA.text(x0[i] + 2.5, -.25, lab, ha='center', va='bottom', fontsize=FS - 1.2, linespacing=.95)
    axA.text(x0[i] + .5, len(FAMS) + .15, '1', ha='center', va='top', fontsize=FS - 2)
    axA.text(x0[i] + 4.5, len(FAMS) + .15, '5', ha='center', va='top', fontsize=FS - 2)
xl = (-.5, x0[-1] + 5.5)
axA.set(xlim=xl, ylim=(len(FAMS), 0), yticks=np.arange(len(FAMS)) + .5, yticklabels=FAMS, xticks=[])
axA.tick_params(length=0)
axA.set_xlabel('Mode (1–5, by decreasing eigenvalue)', labelpad=9)
for sp in axA.spines.values():
    sp.set_visible(False)
axE.axhline(1, color='k', lw=.6, ls='--')
axE.set(xlim=xl, xticks=[], yticks=[1, 3, 5])
axE.set_ylabel(r'$\lambda_k/\lambda^{scr}_{max}$')
for sp in ('top', 'right', 'bottom'):
    axE.spines[sp].set_visible(False)
nr = sum(g == 'r' for *_, g in SHOWN)
axE.text((x0[0] + x0[nr - 1] + 5) / 2, 1.08, 'Regulated', color='k', ha='center', transform=axE.get_xaxis_transform(), weight='bold')
axE.text((x0[nr] + x0[-1] + 5) / 2, 1.08, 'Disrupted', color='k', ha='center', transform=axE.get_xaxis_transform(), weight='bold')

for n, (cm, t) in enumerate(((LEAD, 'positive loading'), (OPP, 'negative loading'))):
    cax = fig.add_axes([.42 + .25 * n, .425, .12, .012])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm, cm), cax=cax, orientation='horizontal', ticks=[0, 10, 20])
    cb.ax.set_xticklabels(['0', '10', '≥20'])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, labelsize=FS - 1.5, pad=1)
    cax.set_title(t, fontsize=FS - .5, pad=2)
fig.text(.40, .43, r'$-\log_{10}$ FDR', ha='right', va='center')

# ---- B: loadings --------------------------------------------------------------------
np.random.seed(0)                          # only the scrambled threshold is random
d = pd.read_csv(os.path.join(_REPO, 'data_for_paper', 'adam_matrix_filtered2.csv'), index_col=0)
ev, V, thr, kept = af.get_eig_vectors(d.values.astype(float), n_top=5)
g = np.array([c.split('_', 1)[1] if '_' in c else c for c in d.columns[kept]])
gl = np.char.lower(g.astype(str))
sig38 = {l.strip().lower() for l in open(os.path.join(_REPO, 'metadata', 'regulondb_sigma38_regulon.txt'))
         if l.strip() and not l.startswith('#')}
ribo = np.array([x[:3] in ('rpl', 'rps', 'rpm') for x in gl])
mot = np.array([x[:3] in ('fli', 'flg', 'flh', 'che', 'mot') or x in ('tar', 'tsr', 'tap', 'trg', 'aer') for x in gl])
rp = np.array([x in sig38 or x == 'rpos' for x in gl]) & ~ribo & ~mot   # regulon plus rpoS itself
v1, v4 = V[0].copy(), V[3].copy()
v1 *= np.sign(v1[ribo].mean())
v4 *= np.sign(v4[mot].mean())
axB = fig.add_axes([.09, .075, .40, .27])
axB.scatter(v1[~(ribo | mot | rp)], v4[~(ribo | mot | rp)], s=2, c='#cfcfcf', lw=0, rasterized=True)
GR = [(rp, '#7B3FA0', 's', 'RpoS regulon'), (mot, '#d99a00', '^', 'Motility, chemotaxis'), (ribo, '#1b7837', 'o', 'Ribosomal proteins')]
for m, c, mk, l in GR:
    axB.scatter(v1[m], v4[m], s=9, c=c, marker=mk, lw=.2, edgecolors='white')
axB.axhline(0, color='k', lw=.4); axB.axvline(0, color='k', lw=.4)
OFF = {'rpoS': (-4, -2, 'right'), 'dps': (-4, -2, 'right'), 'fliC': (4, -1, 'left'), 'cheA': (4, 0, 'left')}
for name, (dx, dy, ha) in OFF.items():
    i = np.where(g == name)[0][0]
    axB.annotate(name, (v1[i], v4[i]), xytext=(dx, dy), textcoords='offset points', fontsize=FS - 1, style='italic', ha=ha)
axB.set(xlim=(-.125, .13), ylim=(-.115, .18), xlabel='Loading, mode 1', ylabel='Loading, mode 4')
axB.set_title('Exponential (McNulty et al.)', fontsize=FS)
axB.legend(handles=[Line2D([], [], marker=mk, color=c, ls='', ms=3.5, label=l) for _, c, mk, l in GR[::-1]],
           frameon=False, loc='upper left', bbox_to_anchor=(1.0, 1.0), handletextpad=.1)

# ---- C: genes above weighted-score threshold ------------------------------------------
THR = 1e-3
cnt = {s: int((pd.read_csv(os.path.join(EIG, 'weighted_loading', 'scores', s + '.csv')).score > THR).sum()) for s, *_ in SAMPLES}
r = [cnt[s] for s, _, q in SAMPLES if q == 'r']
dd = [cnt[s] for s, _, q in SAMPLES if q == 'd']
U, p = stats.mannwhitneyu(r, dd)
axC = fig.add_axes([.78, .075, .205, .27])
for i, (vals, c) in enumerate(((r, REG), (dd, DIS))):
    axC.scatter(i + np.linspace(-.16, .16, len(vals)), vals, s=14, c=c, lw=0, alpha=.9)
    axC.plot([i - .28, i + .28], [np.median(vals)] * 2, c='k', lw=1)
axC.set(xlim=(-.6, 1.6), ylim=(0, max(r) * 1.15), xticks=[0, 1], xticklabels=['Regulated', 'Disrupted'])
axC.set_ylabel(r'Genes with $s_i > 10^{-3}$')
axC.set_title(f'p = {p:.3f}', fontsize=FS)
for a in (axB, axC):
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
for l, x, y in (('A', .01, .985), ('B', .01, .375), ('C', .715, .375)):
    fig.text(x, y, l, fontsize=11, weight='bold', va='top')

fig.savefig(os.path.join(_HERE, 'figure_s_eigenvector.pdf'), dpi=300)
fig.savefig(os.path.join(_HERE, 'figure_s_eigenvector_preview.png'), dpi=220)

# ---- numbers ------------------------------------------------------------------------
L = [f'samples: {len(SAMPLES)}; modes: {5 * len(SAMPLES)}; enriched modes: {T.groupby(["file", "mode"]).ngroups}']
for f in FAMS:
    q = T[T.program == f]
    L.append(f'{f}: {q.file.nunique()} samples, {q.groupby(["file", "mode"]).ngroups} modes; '
             f'regulated {q[q.group == "regulated"].file.nunique()}, disrupted {q[q.group == "disrupted"].file.nunique()}: '
             + ', '.join(sorted(q['sample'].unique())))
L.append('no enriched term: ' + ', '.join(l.replace('\n', ' ') for s, l, _ in SAMPLES if s not in set(T.file)))
L.append('modes enriched at both loading signs: ' + '; '.join(f'{a} mode {b}' for (a, b), q in T.groupby(['sample', 'mode']) if q.loading.nunique() == 2))
bgm = ~(ribo | mot | rp)
for nm, m in (('RpoS regulon', rp), ('ribosomal', ribo), ('motility', mot)):
    for vn, v in (('mode1', v1), ('mode4', v4)):
        L.append(f'McNulty {vn} {nm}: n={m.sum()}, median {np.median(v[m]):.4f}, negative {np.mean(v[m] < 0):.0%} '
                 f'(other genes {np.median(v[bgm]):.4f}, {np.mean(v[bgm] < 0):.0%}); MWU p={stats.mannwhitneyu(v[m], v[bgm]).pvalue:.1e}')
L.append(f'genes s_i>1e-3: regulated {r} median {np.median(r)}; disrupted {dd} median {np.median(dd)}; U={U}, p={p:.4f}')
for t in (5e-4, 7.5e-4, 1e-3, 1.25e-3, 1.5e-3, 2e-3):
    q = {s: (pd.read_csv(os.path.join(EIG, 'weighted_loading', 'scores', s + '.csv')).score > t).sum() for s, *_ in SAMPLES}
    a, b = [q[s] for s, _, z in SAMPLES if z == 'r'], [q[s] for s, _, z in SAMPLES if z == 'd']
    L.append(f'  threshold {t:g}: medians {np.median(a)} vs {np.median(b)}, p={stats.mannwhitneyu(a, b).pvalue:.4f}')
open(os.path.join(EIG, 'eigenvector_figure_stats.txt'), 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
