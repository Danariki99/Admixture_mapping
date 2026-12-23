"""
UKBB HLA-region ancestry-window counts.

Counts, for the extended MHC region (xMHC, chr6:25,726,063-33,400,644, hg19), the
number of window x haplotype assignments per ancestry, computed on the complete
sample set (to validate against the old table), on the KING-cutoff FILTERED
cohort, and on the filtered individuals with >99% EUR-like global ancestry
(global ancestry from final_counts_chr*.csv, chr6 excluded, so that the MHC
itself does not enter the definition of the subgroup).

Reads the chr6 RFMix .msp.tsv directly (no snputils) and streams it, so it only
fully parses the ~MHC windows.

Output: hla_region_ancestry_counts.csv  (rows: complete / filtered / filtered EUR>99%; cols: ancestries)
"""

import os
import numpy as np
import pandas as pd

MSP  = '/private/groups/ioannidislab/smeriglio/out_cleaned_codes/msp_files/ukbb/ukb_hap_chr6_v2_rfmix.msp.tsv'
KEEP = '/private/groups/ioannidislab/smeriglio/out_cleaned_codes/kcutoff_177/kcutoff_177.king.cutoff.in.id'
COUNTS_DIR = '/private/groups/ioannidislab/smeriglio/out_cleaned_codes/ancestry_keep_files_old/ukbb/counts'
OUT  = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hla_region_ancestry_counts.csv')

MHC_START, MHC_END = 25_726_063, 33_400_644          # extended MHC (xMHC), hg19
ANC = ['AFR', 'AHG', 'EAS', 'EUR', 'NAT', 'OCE', 'SAS', 'WAS']   # codes 0..7
EUR_THRESHOLD = 99.0                                  # % EUR-like global ancestry, chr6 excluded


def read_keep():
    keep = set()
    with open(KEEP) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith('#'):
                keep.add(s)
    return keep


def eur99_ids(keep_ids):
    """Filtered IDs with >99% EUR-like global ancestry, from the per-chromosome
    window x haplotype counts summed over all autosomes except chr6."""
    tot = None
    for chrom in range(1, 23):
        if chrom == 6:
            continue
        df = pd.read_csv(os.path.join(COUNTS_DIR, f'final_counts_chr{chrom}.csv'), dtype={'#IID': str})
        df = df[df['#IID'].isin(keep_ids)].set_index('#IID')[ANC]
        tot = df if tot is None else tot.add(df, fill_value=0)
    eur_pct = 100 * tot['EUR'] / tot.sum(axis=1)
    return set(eur_pct.index[eur_pct > EUR_THRESHOLD])


if __name__ == '__main__':
    keep = read_keep()
    print(f'KING-cutoff keep IDs: {len(keep):,}')
    eur99 = eur99_ids(keep)
    print(f'EUR > {EUR_THRESHOLD}% (chr6 excluded): {len(eur99):,}')

    # ── Stream the MSP ────────────────────────────────────────────────────────
    with open(MSP) as f:
        codes_line = f.readline()                        # subpopulation codes
        header = f.readline().rstrip('\n').split('\t')
        hap_cols = header[6:]                             # e.g. 2502845.0
        sample_ids = np.array([c.split('.')[0] for c in hap_cols])
        filt_idx = np.where(np.isin(sample_ids, list(keep)))[0]
        eur99_idx = np.where(np.isin(sample_ids, list(eur99)))[0]
        n_hap = len(hap_cols)
        print(f'Haplotype columns: {n_hap:,}  ({n_hap // 2:,} samples in MSP)')
        print(f'Filtered haplotype columns: {len(filt_idx):,}  ({len(filt_idx) // 2:,} samples)')
        print(f'Filtered EUR>99% haplotype columns: {len(eur99_idx):,}  ({len(eur99_idx) // 2:,} samples)')

        full_counts = np.zeros(8, dtype=np.int64)
        filt_counts = np.zeros(8, dtype=np.int64)
        eur99_counts = np.zeros(8, dtype=np.int64)
        n_windows = 0

        for line in f:
            parts = line.split('\t', 6)
            spos, epos = int(parts[1]), int(parts[2])
            if not (spos < MHC_END and epos > MHC_START):   # overlap with MHC
                continue
            n_windows += 1
            codes = np.array(parts[6].split(), dtype=np.int8)
            if len(codes) != n_hap:
                raise ValueError(f'window {spos}-{epos}: {len(codes)} codes != {n_hap}')
            full_counts += np.bincount(codes, minlength=8)
            filt_counts += np.bincount(codes[filt_idx], minlength=8)
            eur99_counts += np.bincount(codes[eur99_idx], minlength=8)

    print(f'\nMHC windows counted: {n_windows}')

    df = pd.DataFrame(
        [full_counts, filt_counts, eur99_counts],
        index=['complete_samples', 'filtered_kingcutoff', 'filtered_kingcutoff_EUR99'],
        columns=ANC,
    )
    df['TOTAL'] = df[ANC].sum(axis=1)
    df.to_csv(OUT)
    print(f'\nSaved → {OUT}\n')

    pd.set_option('display.width', 200)
    print('=== HLA-region window x haplotype counts ===')
    print(df.to_string())

    print('\n=== proportions (%) per row ===')
    prop = df[ANC].div(df['TOTAL'], axis=0) * 100
    print(prop.round(3).to_string())
