"""
Ancestry-proportion comparison table (KING-cutoff FILTERED cohort, Table S4):
  - Global      : genome-wide window x haplotype ancestry counts
  - HLA (xMHC)  : counts inside the extended MHC (from hla_region_ancestry_counts.csv)
  - Non-HLA     : Global - HLA
The same three rows are repeated for the filtered individuals with >99% EUR-like
global ancestry (chr6 excluded from the definition; see hla_region_ancestry_counts.py),
in whom non-EUR calls are expected to be rare.

Global counts come from the per-sample per-chromosome final_counts_chr*.csv,
summed over the KING-cutoff samples and over all autosomes. HLA counts are the
'filtered_kingcutoff' / 'filtered_kingcutoff_EUR99' rows of hla_region_ancestry_counts.csv
(extended MHC, hg19). Run hla_region_ancestry_counts.py first.

Outputs:
  hla_global_comparison_counts.csv        (Global / HLA / Non-HLA, raw counts)
  hla_global_comparison_proportions.csv   (same, row-normalised %)
"""

import os
import numpy as np
import pandas as pd
import openpyxl

from hla_region_ancestry_counts import COUNTS_DIR, KEEP, read_keep, eur99_ids

HERE       = os.path.dirname(os.path.abspath(__file__))
HLA_CSV    = os.path.join(HERE, 'hla_region_ancestry_counts.csv')
OUT_COUNTS = os.path.join(HERE, 'hla_global_comparison_counts.csv')
OUT_PROP   = os.path.join(HERE, 'hla_global_comparison_proportions.csv')

ANC = ['AFR', 'AHG', 'EAS', 'EUR', 'NAT', 'OCE', 'SAS', 'WAS']

# ── KING-cutoff keep IDs and >99% EUR-like subgroup ───────────────────────────
keep_ids = read_keep()
print(f'KING-cutoff keep IDs: {len(keep_ids):,}')
eur99 = eur99_ids(keep_ids)
print(f'EUR > 99% (chr6 excluded): {len(eur99):,}')

# ── Genome-wide global counts (filtered), summing all autosomes ───────────────
global_counts = pd.Series(0, index=ANC, dtype=np.int64)
global_eur99 = pd.Series(0, index=ANC, dtype=np.int64)
matched = None
for chrom in range(1, 23):
    f = os.path.join(COUNTS_DIR, f'final_counts_chr{chrom}.csv')
    df = pd.read_csv(f)
    df['#IID'] = df['#IID'].astype(str)
    df = df[df['#IID'].isin(keep_ids)]
    if matched is None:
        matched = len(df)
        print(f'  chr1 matched samples: {matched:,}')
    global_counts += df[ANC].sum()
    global_eur99 += df.loc[df['#IID'].isin(eur99), ANC].sum()
print(f'Global counts computed over {matched:,} filtered samples\n')

# ── HLA (extended MHC) counts, filtered ───────────────────────────────────────
hla = pd.read_csv(HLA_CSV, index_col=0)
hla_counts = hla.loc['filtered_kingcutoff', ANC].astype(np.int64)
hla_eur99 = hla.loc['filtered_kingcutoff_EUR99', ANC].astype(np.int64)

# ── Non-HLA = Global - HLA ────────────────────────────────────────────────────
nonhla_counts = global_counts - hla_counts
nonhla_eur99 = global_eur99 - hla_eur99

table = pd.DataFrame(
    [global_counts, hla_counts, nonhla_counts, global_eur99, hla_eur99, nonhla_eur99],
    index=['Global', 'HLA_xMHC', 'Non_HLA', 'Global_EUR99', 'HLA_xMHC_EUR99', 'Non_HLA_EUR99'],
)[ANC]
table['TOTAL'] = table.sum(axis=1)
table.to_csv(OUT_COUNTS)
table.to_excel(OUT_COUNTS.replace('.csv', '.xlsx'), index=True, index_label='Region')

prop = table[ANC].div(table['TOTAL'], axis=0) * 100
prop.to_csv(OUT_PROP)
prop.to_excel(OUT_PROP.replace('.csv', '.xlsx'), index=True, index_label='Region')

pd.set_option('display.width', 220)
print('=== counts ===')
print(table.to_string())
print('\n=== proportions (%) ===')
print(prop.round(3).to_string())
print(f'\nSaved → {OUT_COUNTS}')
print(f'Saved → {OUT_PROP}')
