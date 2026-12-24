"""Supplementary table: overview of all sequencing datasets (Reviewer #5, comment 2.3).

Cell, gene and UMI statistics are computed here from the analysed matrices. GMP-Cor and
permutation p are read from the stored result files. Selection rules are written by hand;
how each one was established is documented in
documents/second_revision/analyses/dataset_overview_table.md.

Statistics of matrices outside this repository (MGH66, PC9) come from
dataset_overview_external_stats.py. The 480 min bulk counts are read from the
neighbouring rnaseq_correlations folder.

Run from anywhere:  python scripts/dataset_overview_table.py [output.xlsx]
Output: documents/second_revision/supplementary_table_datasets.xlsx (overwritten, including any
        edits made by hand in Excel; pass another path to compare first)
"""
import os
import sys

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    ROOT, 'documents', 'second_revision', 'supplementary_table_datasets.xlsx')
RNASEQ = os.path.join(os.path.dirname(ROOT), 'rnaseq_correlations', 'data')
P = lambda *a: os.path.join(ROOT, *a)
NA = 'n/a'

metrics = pd.read_csv(P('results', 'data_metrics', 'data_metrics.csv')).set_index('file_name')
petri = pd.read_csv(P('results', 'petri_seq', 'raw', 'petri_seq_rebuttal_figure_20261217_153814.csv')).set_index('dataset')
matq = pd.read_csv(P('results', 'matq_seq', 'raw', 'matq_seq_log_only_800genes_20261223_100738.csv'))
matq = matq[matq['scale'] == 'log'].set_index('phase')
pc9 = pd.read_csv(P('results', 'cancer_pc9', 'pc9_day14_gmp_cor.csv')).set_index('sample')
external = pd.read_csv(P('results', 'dataset_overview', 'external_cell_stats.csv')).set_index('dataset')


def stats(m, detect=0):
    """Per-cell statistics of a cells x genes matrix; a gene is detected above `detect` counts."""
    g, u = (m > detect).sum(1), m.sum(1)
    return dict(cells=m.shape[0], genes=m.shape[1], g_mean=g.mean(), g_med=np.median(g),
                u_mean=u.mean(), u_med=np.median(u), nz=(m > detect).mean())


def matrix(*path):
    return pd.read_csv(P(*path), index_col=0).values


COLS = [('Dataset', 'name', 47), ('Group', 'group', 11), ('Experiment', 'exp', 11),
        ('Condition', 'cond', 34), ('Organism and strain', 'strain', 30), ('Method', 'method', 13),
        ('Source', 'source', 25), ('Cell selection', 'cellsel', 44),
        ('Cells analysed', 'cells', 10),
        ('Gene selection', 'genesel', 40), ('Genes analysed', 'genes', 10),
        ('Detected genes per cell, mean', 'g_mean', 11), ('Detected genes per cell, median', 'g_med', 11),
        ('UMIs per cell, mean', 'u_mean', 11), ('UMIs per cell, median', 'u_med', 11),
        ('Detected entries in matrix', 'nz', 11), ('GMP-Cor', 'gmp', 9), ('Permutation p', 'p', 12),
        ('Matrix file', 'file', 34)]

KLYR = 'E. coli KLYR'
VAPC = 'E. coli MG1655 intRCmCH, S*GFP plasmid'
OWN = 'This study'
FANO2 = 'Fano factor > 1 in both samples of the pair; 16S rRNA, kanR and mCherry probes removed'
FANO2000 = '2,000 protein-coding genes with the highest Fano factor; kanR and mCherry probes removed'
FANO1800 = '1,800 genes with the highest Fano factor; GFP, lacI and ampR probes removed'
SHX = 'Dis-Arrest: SHX (0.5 mg/ml), 24 h'
REG = 'Reg-Arrest: natural starvation, 24 h'
T400 = '400 < total UMIs < 20,000 (16S rRNA included); 1,000 cells drawn at random'
T200 = '200 < total UMIs < 10,000 (16S rRNA included); 1,000 cells drawn at random'


def own(name, group, exp, cond, strain, cellsel, genesel, file, source=OWN, method='ProBac-seq'):
    r = metrics.loc[file]
    d = stats(matrix('data_for_paper', file))
    d.update(name=name, group=group, exp=exp, cond=cond, strain=strain, method=method, source=source,
             cellsel=cellsel, genesel=genesel, gmp=r['sum_denoised_ev'], p=r['permutation_p'],
             file='data_for_paper/' + file)
    return d


def vapc(name, group, hours, cut, file):
    return own(name, group, '1b', f'VapC induction (aTc), {hours} h', VAPC,
               f'900 called cells with the most UMIs (> {cut} UMIs)', FANO1800, file)


def disarrest(name, cut, file):
    # UMIs in protein-coding genes; any upper limit from 886 to 957 gives the same cells
    return own(name, D, '1a', SHX, KLYR, f'{cut} < UMIs < 900; all cells kept', FANO2000, file)


R, D = 'Regulated', 'Disrupted'
sections = [('ProBac-seq datasets of this study', [
    own('Exponential 1', R, '1b', 'Exponential growth (before induction)', 'E. coli MG1655, S*GFP plasmid',
        '95< total UMIs; all cells kept',  # taken from barcodes with at least 2 ampR UMIs
        '2,000 genes with the highest Fano factor; plasmid genes (ampR, lacI, GFP) removed',
        'Expira_biorep_t0A_filtered.csv'),
    own('Regulated', R, '2', 'Untreated (Regulated)', KLYR, '800 < total UMIs < 20,000 (16S rRNA included); all cells kept',
        'Fano factor > 1; 16S rRNA, kanR and mCherry probes removed', 'sample_2b_filtered.csv'),
    own('Reg-Arrest 2A', R, '2', REG, KLYR, T200, FANO2, 'sample_13b_filtered.csv'),
    own('Reg-Arrest 2B', R, '2', REG, KLYR, T200, FANO2, 'sample_15b_filtered.csv'),
    vapc('VapC 2h', R, 2, 385, 'VapC_biorep_t2A_filtered.csv'),
    vapc('VapC 5h A', R, 5, 697, 'VapC_biorep_t5A_filtered.csv'),
    vapc('VapC 5h B', R, 5, 545, 'VapC_biorep_t5B_filtered.csv'),
    vapc('VapC 24h', D, 24, 463, 'VapC_biorep_tONA_filtered.csv'),
    disarrest('Dis-Arrest 1A', 43, 'SHX_biorep2A.csv'),
    disarrest('Dis-Arrest 1B', 40, 'SHX_biorep2B.csv'),
    disarrest('Dis-Arrest 2', 64, 'SHX_biorep4A.csv'),
    disarrest('Dis-Arrest 3', 61, 'SHX_biorep6A.csv'),
    own('Dis-Arrest 4A', D, '2', SHX, KLYR, T400, FANO2, 'sample_13a_filtered.csv'),
    own('Dis-Arrest 4B', D, '2', SHX, KLYR, T400, FANO2, 'sample_15a_filtered.csv'),
])]

MA, ALLCDS = 'Ma et al. 2023; GSE180237, ', 'All coding genes detected in at least one cell'
ext = [
    own('Exponential E. coli (McNulty et al.)', R, None, 'Exponential growth', 'E. coli',
        '1,000 cells with the most UMIs (> 281 UMIs)', 'More than 20 UMIs in total over the analysed cells',
        'adam_matrix_filtered2.csv', source='McNulty et al. 2023; GSE223752, GSM6994840'),
    own('Exponential E. coli (Ma et al.)', R, None, 'Exponential growth, untreated', 'E. coli',
        'At least 15 UMIs', ALLCDS, 'deb_Ec_CDS_untreated.csv', MA + 'GSM5456503', 'BacDrop'),
    own('Exponential K. pneumoniae (Ma et al.)', R, None, 'Exponential growth, untreated', 'K. pneumoniae',
        'At least 38 UMIs', ALLCDS, 'deb_KP_CDS_untreated.csv', MA + 'GSM5456506', 'BacDrop'),
]
d = external.loc['MGH66'].to_dict()
d.update(name='K. pneumoniae MGH66 (subsampling analysis)', cond='Untreated', strain='K. pneumoniae MGH66',
         method='BacDrop', source=MA + 'GSM5456486',
         cellsel='At least 30 UMIs; random subsets of 500 to 8,000 cells',
         genesel='2,000 genes with the highest mean normalised expression',
         gmp='62 to 168 (500 to 8,000 cells)', p=NA, file='from GEO')
ext.append(d)
for name, f, cond in [('Exponential 1 (PETRI-seq)', 'WT_1hr_20220331', 'Exponential, 1 h after dilution'),
                      ('Exponential 2 (PETRI-seq)', 'WT_1hr_20220527', 'Exponential, 1 h after dilution'),
                      ('Exponential 3 (PETRI-seq)', 'wt_1hr_20231016', 'Exponential, 1 h after dilution'),
                      ('Stationary 1 (PETRI-seq)', 'WT_stat_20220331', 'Stationary phase, overnight culture'),
                      ('Stationary 2 (PETRI-seq)', 't4_undil_WT_20210722', 'Stationary phase, bioreactor')]:
    r = petri.loc[f]
    d = stats(matrix('petri-seq_data', f + '.csv'))
    d.update(name=name, cond=cond, strain='E. coli MG1655', method='PETRI-seq',
             source='Blattman et al. 2024; GSE229435',
             cellsel=f"1,000 cells with the most total UMIs (at least {r['min_total_umi']:,.0f}, rRNA included)",
             genesel='2,000 coding genes with the highest mean expression (genes tied at the cutoff dropped)',
             gmp=r['gmp_cor'], p=NA, file=f'petri-seq_data/{f}.csv')
    ext.append(d)
for name, ph, od, f in [('Early exponential (MATQ-seq)', 'EEP', '0.1', 'EEP_early_exponential'),
                        ('Mid-exponential (MATQ-seq)', 'MEP', '0.3', 'MEP_mid_exponential'),
                        ('Late exponential (MATQ-seq)', 'LEP', '1.0', 'LEP_late_exponential'),
                        ('Early stationary (MATQ-seq)', 'ESP', '2.0', 'ESP_early_stationary')]:
    r = matq.loc[ph]
    d = stats(matrix('matq-seq_data', f + '.csv'), detect=5)
    d.update(name=name, cond=f"{name.split(' (')[0]}, OD {od}", strain='S. Typhimurium SL1344',
             method='MATQ-seq', source='Homberger et al. 2023; GSE218632', u_mean=NA, u_med=NA,
             cellsel='Number of detected genes within 2 SD of the mean of the growth phase',
             genesel='800 coding genes with the highest mean normalised expression',
             gmp=r['gmp_cor'], p=r['p'], file=f'matq-seq_data/{f}.csv')
    ext.append(d)
sections.append(('Published bacterial datasets', ext))

canc = []
for rep in (1, 2):
    for lev, lab in [('low', 'proliferating'), ('med', 'intermediate'), ('high', 'arrested')]:
        r = external.loc[f'14_rep{rep}_{lev}'].to_dict()
        r.update(name=f'PC9 {lab}, replicate {rep}', cond=f'Osimertinib, 14 days; {lab} cells',
                 strain='Human PC9 cell line', method='10x Genomics', source='Oren et al. 2021; GSE150949',
                 cellsel='400 cells with the most total UMIs',
                 genesel='Top 400 marker genes of each of two clusters',
                 gmp=pc9.loc[f'14_rep{rep}_{lev}', 'GMP_Cor'], p=NA, file='from GEO')
        canc.append(r)
sections.append(('Cancer cell dataset', canc))

# ---------------------------------------------------------------- bulk
BCOLS = [('Dataset', 'name', 30), ('Condition', 'cond', 44), ('Source', 'source', 44),
         ('Organism and strain', 'strain', 30), ('Samples', 'n', 17), ('Replicates', 'reps', 40),
         ('Mapped reads per sample, median (millions)', 'med', 15),
         ('Detected genes per sample, median', 'g', 17), ('Count file', 'file', 38)]


def bulk(path, prefix, name, cond, reps, source=OWN, file='from ArrayExpress'):
    c = pd.read_csv(path, index_col=0)
    c = c.loc[[not str(i).startswith(('ERCC', '__')) for i in c.index]]
    c = c[[x for x in c.columns if x.startswith(prefix)]]
    return dict(name=name, cond=cond, source=source, strain=KLYR, n=c.shape[1], reps=reps,
                med=(c.sum() / 1e6).median(), g=(c > 0).sum().median(), file=file)


THREE = '3 biological replicates, one of them with 3 technical replicates'
MAIN = dict(source='Rotem et al. (E-MTAB-14332)', file='bulk_data/bulk_count_data.csv')
B = P('bulk_data', 'bulk_count_data.csv')
bulk_rows = [
    bulk(B, 'EXP', 'Exponential', 'Exponential growth', THREE, **MAIN),
    bulk(B, 'CASP', 'Reg-Arrest', REG, THREE, **MAIN),
    bulk(B, 'Disrupted', 'Dis-Arrest', SHX, THREE, **MAIN),
    bulk(P('bulk_data', 'time_in_shx_count_data.csv'), ('Disrupted', 'EXP'), 'Dis-Arrest time course',
         'Before SHX (t0) and 8 time points in SHX', '1 per time point'),
    bulk(os.path.join(RNASEQ, 'casp480_count_data.csv'), 'CASP480', 'Early Reg-Arrest',
         'Reg-Arrest at 480min after entry into stationary phase', 4),
]

NOTES = [
    ('Cells, genes and counts', 'Computed from the matrices used for GMP-Cor, after all cell and gene selection.'),
    ('Group', 'Classification used for the comparison of regulated and disrupted samples. Blank: not part of that comparison.'),
    ('Experiment', 'Experiments 1a and 1b were run in parallel; experiment 2 was run separately (Supplementary Information).'),
    ('Cell selection', 'Limits on UMIs per barcode. For Reg-Arrest 1, 2A, 2B and Dis-Arrest 4A, 4B the limits apply to total UMIs including the 16S rRNA probes. The 16S probes are not in the analysed matrix, so UMIs per cell in the table are much lower than the limit. For Dis-Arrest 1A, 1B, 2 and 3 the limits apply to UMIs in protein-coding genes (pseudogenes included); the upper limit removed 1 to 5 barcodes per sample. For Exponential 1 the limit applies to total UMIs before the plasmid genes were removed.'),
    ('Genes analysed', 'Can be slightly below the target number, because genes tied at the cutoff are dropped and rRNA, plasmid and reporter probes are removed after ranking.'),
    ('Detected genes per cell', 'Genes with at least one UMI among the analysed genes. MATQ-seq: genes with more than 5 reads, the detection limit of the original study. The values depend on the number of genes analysed.'),
    ('UMIs per cell', 'Sum over the analysed genes. MATQ-seq has no UMIs.'),
    ('Detected entries in matrix', 'Fraction of cell-gene entries in which the gene is detected.'),
    ('GMP-Cor', 'Compare only between matrices of equal size, from the same method and with the same processing. MATQ-seq counts were log-transformed; all others were not.'),
    ('Permutation p', '2,000 scrambled matrices (smallest possible value 0.0005); MATQ-seq: 1,000 (0.001). n/a: no permutation test was run.'),
    ('Bulk RNA-seq', 'Mapped reads are reads assigned to genes, without ERCC spike-ins. Detected genes have at least one read.'),
    ('Data availability', 'Datasets of this study: ArrayExpress E-MTAB-15651 and E-MTAB-15652. Matrix and count files: https://github.com/alongutf/dysregulated-persistence'),
]

# ---------------------------------------------------------------- write
F = 'Arial'
HEAD, SEC = (PatternFill('solid', fgColor=c) for c in ('1F3864', 'D9E2F3'))
line = Border(bottom=Side(style='thin', color='BFBFBF'))
FMT = dict(cells='#,##0', genes='#,##0', g_mean='#,##0.0', g_med='#,##0.0', u_mean='#,##0.0',
           u_med='#,##0.0', nz='0.0%', gmp='0.0', p='0.0000', n='0', med='0.0', g='#,##0')


def sheet(ws, title, cols, groups):
    ws['A1'] = title
    ws['A1'].font = Font(name=F, bold=True, size=12)
    for j, (h, _, w) in enumerate(cols, 1):
        c = ws.cell(3, j, h)
        c.font, c.fill = Font(name=F, bold=True, size=9, color='FFFFFF'), HEAD
        c.alignment = Alignment(wrap_text=True, vertical='center', horizontal='center')
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.row_dimensions[3].height = 52
    i = 4
    for sec, rows in groups:
        if sec:
            for j in range(1, len(cols) + 1):
                ws.cell(i, j).fill = SEC
            ws.cell(i, 1, sec).font = Font(name=F, bold=True, size=9)
            i += 1
        for r in rows:
            lines = 1
            for j, (_, k, w) in enumerate(cols, 1):
                v = r.get(k)
                v = v.item() if isinstance(v, np.generic) else v
                c = ws.cell(i, j, v)
                num = isinstance(v, (int, float)) or v == NA
                c.font, c.border = Font(name=F, size=9, bold=(j == 1)), line
                c.alignment = Alignment(wrap_text=True, vertical='center', horizontal='right' if num else 'left')
                if num and k in FMT:
                    c.number_format = FMT[k]
                if isinstance(v, str):
                    lines = max(lines, int(np.ceil(len(v) * 1.12 / w)))
            ws.row_dimensions[i].height = 12.5 * lines + 3
            i += 1
    ws.freeze_panes = 'B4'
    ws.sheet_view.showGridLines = False
    ws.page_setup.orientation, ws.page_setup.paperSize = 'landscape', 8  # A3
    ws.page_setup.fitToWidth, ws.page_setup.fitToHeight = 1, 0
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.print_title_rows = '3:3'


wb = Workbook()
sheet(wb.active, 'Single-cell RNA-seq datasets used in this study', COLS, sections)
wb.active.title = 'Single-cell RNA-seq'
sheet(wb.create_sheet('Bulk RNA-seq'), 'Bulk RNA-seq datasets used in this study', BCOLS, [(None, bulk_rows)])
ws = wb.create_sheet('Notes')
ws.column_dimensions['A'].width, ws.column_dimensions['B'].width = 28, 110
ws.sheet_view.showGridLines = False
for i, (a, b) in enumerate([('Column', 'Definition')] + NOTES, 1):
    for j, v in enumerate((a, b), 1):
        c = ws.cell(i, j, v)
        c.font = Font(name=F, size=9, bold=(j == 1 or i == 1), color='FFFFFF' if i == 1 else '000000')
        c.alignment = Alignment(wrap_text=True, vertical='top')
        if i == 1:
            c.fill = HEAD
    ws.row_dimensions[i].height = 12.5 * int(np.ceil(len(b) * 1.05 / 110)) + 3
wb.save(OUT)

if __name__ == '__main__':
    pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 99)
    print(pd.DataFrame([r for _, rows in sections for r in rows])[
        ['name', 'cells', 'genes', 'g_mean', 'g_med', 'u_mean', 'u_med', 'nz', 'gmp', 'p']].to_string())
    print(pd.DataFrame(bulk_rows).drop(columns=['strain', 'file']).to_string())
    print('wrote', OUT)
