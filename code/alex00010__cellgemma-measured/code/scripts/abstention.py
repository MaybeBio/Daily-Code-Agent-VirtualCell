"""Abstention wrapper for CellGemma: separates the prior from the specific delta.

THE PROBLEM
-----------
CellGemma returns ONE number per gene, which is the sum of two different things:
  A = mean_delta_global, the fixed prior of the dataset. It does NOT depend on your experiment.
  B = the specific delta of the perturbation you asked about.
And when the gene does NOT appear in the +GENE/-GENE list of stage 1, the ExpressionDecoder
silently substitutes that gene's mean_delta_global: B = 0 and the output is pure A, with no warning.
Measured by nminusonee/cellgemma-diagnostics over 5.430 runs: CD274 falls to the prior 94,71 %
of the time, GPNMB 98,45 %.

WHAT THIS DOES
--------------
For each gene you ask about, it checks whether it came out in the stage 1 list and issues a verdict:
  'prior only: abstain'   -> the gene was not named. B = 0 BY CONSTRUCTION of the decoder,
                             not by estimation. The prediction is A and contains nothing about your
                             drug. Do not use it.
  'specific signal'       -> the gene was named, with its rank in the list. B != 0.
With several replicates it gives the fraction of runs in which it was named, which is the honest figure.

STATED LIMIT: the VALUE of B can only be computed by running the decoder, which needs
the baseline expression of the cell. This tool does not do that: it works on already-saved
generations and without a GPU. When the gene is not named, B = 0 exactly and the answer is complete.

Usage:
    python scripts/abstention.py <generaciones.json> [--decoder tahoe] [--genes ATXN2,APP,SOD1]
    python scripts/abstention.py <generaciones.json> --genes-high-prior 20
"""
import json, io, sys, os, re, argparse

def cargar_prior(decoder):
    p = os.path.join('model', 'decoders', decoder, 'mean_delta_global.json')
    if not os.path.exists(p):
        sys.exit('Prior not found: %s' % p)
    return json.load(io.open(p, encoding='utf-8'))

TOKEN = re.compile(r'([+-])([A-Za-z0-9._-]+)')

def lista_etapa1(salida):
    """Returns [(gene, '+'/'-')] in the order the model emitted them, without repeats."""
    vistos, out = set(), []
    for signo, gen in TOKEN.findall(salida or ''):
        if gen not in vistos:
            vistos.add(gen)
            out.append((gen, signo))
    return out

def analizar(registros, prior, genes):
    filas = []
    listas = [lista_etapa1(r.get('salida', '')) for r in registros]
    for g in genes:
        nombrado, puestos, signos = 0, [], []
        for L in listas:
            pos = next((i + 1 for i, (gen, _) in enumerate(L) if gen == g), None)
            if pos:
                nombrado += 1
                puestos.append(pos)
                signos.append(dict(L)[g])
        n = len(listas)
        a = prior.get(g)
        filas.append({
            'gen': g,
            'A_prior': a,
            'nombrado': nombrado,
            'corridas': n,
            'frac': nombrado / n if n else 0.0,
            'puesto_medio': sum(puestos) / len(puestos) if puestos else None,
            'signos': ''.join(signos) if signos else '',
            'veredicto': ('specific signal' if nombrado == n else
                          'PRIOR ONLY: ABSTAIN' if nombrado == 0 else
                          'INESTABLE: abstente'),
        })
    return filas

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fichero')
    ap.add_argument('--decoder', default='tahoe')
    ap.add_argument('--genes', default='')
    ap.add_argument('--genes-high-prior', type=int, default=0,
                    help='instead of --genes, the N genes with the highest |prior|')
    a = ap.parse_args()

    registros = json.load(io.open(a.fichero, encoding='utf-8'))
    if isinstance(registros, dict):
        registros = registros.get('corridas', [registros])
    prior = cargar_prior(a.decoder)

    if a.genes:
        genes = [g.strip() for g in a.genes.split(',') if g.strip()]
    elif a.genes_high_prior:
        genes = [g for g, _ in sorted(prior.items(), key=lambda kv: -abs(kv[1]))][:a.genes_high_prior]
    else:
        genes = ['ATXN2', 'ATXN1', 'SOD1', 'TARDBP', 'HTT', 'SNCA', 'APP', 'GRN']

    filas = analizar(registros, prior, genes)
    print('File: %s | decoder: %s | runs: %d' % (a.fichero, a.decoder, len(registros)))
    print('%-10s %11s %9s %7s %7s  %s' % ('gene', 'A (prior)', 'named', 'rank', 'signs', 'verdict'))
    print('-' * 74)
    for f in filas:
        print('%-10s %+11.6f %5d/%-3d %7s %7s  %s' % (
            f['gen'],
            f['A_prior'] if f['A_prior'] is not None else float('nan'),
            f['nombrado'], f['corridas'],
            ('%.0f' % f['puesto_medio']) if f['puesto_medio'] else '-',
            f['signos'] or '-',
            f['veredicto']))
    ab = [f['gen'] for f in filas if f['nombrado'] == 0]
    print()
    print('ABSTAIN on %d of %d genes: %s' % (len(ab), len(filas), ', '.join(ab) if ab else '(none)'))
    print('For those, CellGemma\'s prediction is exactly its mean_delta_global:')
    print('it contains no information about the perturbation you asked about.')

if __name__ == '__main__':
    main()
