from pathlib import Path
import csv
import re
import numpy as np
import pandas as pd

ROOT = Path('path/to/data')
FILES = [
    ROOT / 'E-GEOD-26284-query-results.tpmss.tsv',
    ROOT / 'E-MTAB-4101-query-results.tpmss.tsv',
    ROOT / 'E-MTAB-4729-query-results.tpmss.tsv',
]

def read_atlas(path):
    header_line = None
    with path.open('r', encoding='utf-8-sig', errors='replace') as fh:
        for i, line in enumerate(fh):
            if line.startswith('Gene ID\tGene Name\t'):
                header_line = i
                break
    if header_line is None:
        raise ValueError(f'Could not find table header in {path.name}')
    df = pd.read_csv(path, sep='\t', skiprows=header_line, dtype=str)
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    df['Gene ID'] = df['Gene ID'].str.replace(r'\.\d+$', '', regex=True)
    for col in df.columns[2:]:
        df[col] = pd.to_numeric(df[col], errors='coerce').fillna(0.0)
    return df

def clean_cell_line(label):
    s = label.upper()
    if 'A549' in s:
        return 'A549'
    if 'K-562' in s or 'K562' in s:
        return 'K562'
    if 'MCF-7' in s or 'MCF7' in s:
        return 'MCF7'
    return None

series = []
metadata = []
gene_names = {}

for path in FILES:
    experiment = path.name.split('-query-results')[0]
    df = read_atlas(path)
    gene_names.update(dict(zip(df['Gene ID'], df['Gene Name'])))

    for col in df.columns[2:]:
        cell_line = clean_cell_line(col)
        if cell_line is None:
            continue

        fraction = 'whole-cell'
        library = 'unspecified'
        include = True
        reason = 'Standard Expression Atlas TPM profile'

        lower = col.lower()
        if experiment == 'E-GEOD-26284':
            fraction = 'whole-cell' if 'whole cell' in lower else (
                'cytosol' if 'cytosol' in lower else (
                'nucleus' if 'nucleus' in lower else (
                'chromatin' if 'chromatin' in lower else (
                'nucleolus' if 'nucleolus' in lower else (
                'nucleoplasm' if 'nucleoplasm' in lower else 'other')))))
            if 'long polya rna' in lower:
                library = 'long-polyA'
            elif 'long non-polya rna' in lower:
                library = 'long-non-polyA'
            elif 'total rna' in lower:
                library = 'total-RNA'
            include = fraction == 'whole-cell' and library == 'long-polyA'
            reason = ('Comparable whole-cell long-polyA profile' if include
                      else 'Excluded: subcellular fraction or non-polyA/total-RNA assay')

        assay_slug = re.sub(r'[^a-zA-Z0-9]+', '-', col).strip('-')
        if experiment == 'E-GEOD-26284':
            sample_id = f'{cell_line}__{experiment}__{assay_slug}'
        else:
            sample_id = f'{cell_line}__{experiment}'

        metadata.append({
            'sample_id': sample_id,
            'cell_line': cell_line,
            'experiment': experiment,
            'source_column': col,
            'fraction': fraction,
            'library': library,
            'include_bulkformer': include,
            'reason': reason,
        })
        if include:
            s = pd.Series(df[col].to_numpy(float), index=df['Gene ID'], name=sample_id)
            s = s.groupby(level=0).sum()
            series.append(s)

if not series:
    raise RuntimeError('No eligible samples found')

# Samples x genes. Union preserves every Ensembl gene observed; absent/blank TPM is set to 0.
expr = pd.concat(series, axis=1).fillna(0.0).T
expr.index.name = 'sample_id'
expr = expr.reindex(sorted(expr.columns), axis=1)
log_expr = np.log1p(expr)

expr.to_csv(ROOT / 'bulkformer_expression_tpm.csv', float_format='%.6g')
log_expr.to_csv(ROOT / 'bulkformer_expression_log1p_tpm.csv', float_format='%.8g')
pd.DataFrame(metadata).to_csv(ROOT / 'sample_metadata.csv', index=False)

all_genes = expr.columns
pd.DataFrame({
    'gene_id': all_genes,
    'gene_name': [gene_names.get(g, '') for g in all_genes]
}).to_csv(ROOT / 'gene_metadata.csv', index=False)

qc = pd.DataFrame({
    'sample_id': expr.index,
    'n_genes': expr.shape[1],
    'n_nonzero_genes': (expr > 0).sum(axis=1).values,
    'zero_fraction': (expr == 0).mean(axis=1).values,
    'tpm_sum': expr.sum(axis=1).values,
    'max_tpm': expr.max(axis=1).values,
})
qc = qc.merge(pd.DataFrame(metadata)[['sample_id','cell_line','experiment']], on='sample_id', how='left')
qc.to_csv(ROOT / 'bulkformer_input_qc.csv', index=False)

print(f'Created expression matrix: {expr.shape[0]} samples x {expr.shape[1]} genes')
print(pd.DataFrame(metadata).groupby(['cell_line','include_bulkformer']).size())
print(qc[['sample_id','n_nonzero_genes','zero_fraction','tpm_sum']].to_string(index=False))
