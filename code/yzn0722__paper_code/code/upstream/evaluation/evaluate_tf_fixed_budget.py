"""Paired, fixed per-TF budget evaluation for Fig. 4b; no plotting or model inference.

The reference is an incomplete reference network, not independently verified truth.
Run with --help for explicit input paths. Original figures are not overwritten.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
from pathlib import Path
import sys
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
METHODS = ['cos_tok', 'attn', 'cos_hid']

def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def read_edges(path, prediction):
    d = pd.read_csv(path, sep='\t' if prediction else ',')
    required = ['Gene1', 'Gene2'] + (['EdgeWeight'] if prediction else [])
    if not set(required).issubset(d.columns):
        raise ValueError(f'{path}: required columns {required}')
    d = d[required].copy()
    raw_rows = len(d)
    for col in ['Gene1', 'Gene2']:
        d[col] = d[col].fillna('').astype(str).str.strip().str.upper()
    d = d[(d.Gene1 != '') & (d.Gene2 != '')].copy()
    invalid_scores = 0
    if prediction:
        d['EdgeWeight'] = pd.to_numeric(d.EdgeWeight, errors='coerce')
        valid = np.isfinite(d.EdgeWeight)
        invalid_scores = int((~valid).sum())
        d = d[valid].copy()
        if d.empty or d.EdgeWeight.nunique() <= 1:
            raise ValueError(f'{path}: no informative finite score ranking')
    return d, {'path':str(path), 'sha256':digest(path), 'raw_rows':raw_rows,
               'clean_rows':len(d), 'invalid_scores_removed':invalid_scores,
               'self_rows':int((d.Gene1 == d.Gene2).sum()),
               'duplicate_directed_pairs':int(d.duplicated(['Gene1','Gene2']).sum())}

def legacy(reference, paths, source):
    """Extract and execute actual original data functions without plotting imports."""
    names = {'norm_gene','validate_columns','clean_gene_df','load_gt_network',
             'filter_prediction','compute_tf_metrics'}
    tree = ast.parse(source.read_text(encoding='utf-8'))
    nodes = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name in names]
    if {x.name for x in nodes} != names:
        raise ValueError('Original evaluator functions are incomplete')
    env = dict(pd=pd, np=np, Dict=Dict, List=List, Set=Set, Tuple=Tuple, Optional=Optional)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(source), 'exec'), env)
    tfset, genes, n_edges, edges, targets = env['load_gt_network'](str(reference))
    summaries, details = [], []
    for method, path in paths.items():
        pred = env['filter_prediction'](str(path), tfset, genes, n_edges)
        metrics = env['compute_tf_metrics'](pred, gt_edge_dir=edges,
                    gt_targets_by_tf=targets, min_edges=20, score='f1_gt')
        if metrics.empty:
            raise ValueError(f'{method}: original evaluator returned no TFs')
        for scope, frame in [('legacy_actual_plotted_all_eligible',metrics),
                             ('legacy_printed_top100',metrics.head(100))]:
            summaries.append({'method':method,'analysis':scope,'n_tfs':len(frame),
                 'macro_precision':float(frame.precision.mean()),
                 'macro_recall':float(frame.recall.mean()),'macro_f1':float(frame.f1.mean()),
                 'reference_tf_count':len(tfset), 'coverage':len(metrics)/len(tfset)})
        metrics['method'] = method
        details.append(metrics)
    return summaries, pd.concat(details,ignore_index=True)

def rank_edges(frame, tfset, genes, seed):
    d = frame[frame.Gene1.isin(tfset) & frame.Gene2.isin(genes)
              & (frame.Gene1 != frame.Gene2)].copy()
    d['rank_score'] = d.EdgeWeight.abs()
    # Pick the highest absolute-weight instance of each directed pair.
    d = d.sort_values(['rank_score','EdgeWeight'],ascending=[False,False],kind='stable')
    d = d.drop_duplicates(['Gene1','Gene2'])
    d['tie_key'] = [hashlib.sha256(f'{seed}\t{a}\t{b}'.encode()).hexdigest()
                   for a,b in zip(d.Gene1,d.Gene2)]
    d = d.sort_values(['Gene1','rank_score','tie_key'],ascending=[True,False,True],kind='stable')
    d['rank'] = d.groupby('Gene1').cumcount()+1
    return d

def evaluate(reference, frames, budgets, seed):
    ref = reference[reference.Gene1 != reference.Gene2].drop_duplicates(['Gene1','Gene2'])
    ref_genes = set(ref.Gene1) | set(ref.Gene2)
    export_genes = [set(d.Gene1) | set(d.Gene2) for d in frames.values()]
    shared = ref_genes.intersection(*export_genes)
    summaries, per_tf, coverages, cohorts, selected_edges, universes = [], [], [], [], [], []
    for universe_name, genes in [('reference_universe',ref_genes),('shared_export_universe',shared)]:
        r = ref[ref.Gene1.isin(genes) & ref.Gene2.isin(genes)]
        targets = r.groupby('Gene1').Gene2.agg(set).to_dict()
        base = set(targets)
        if not base:
            raise ValueError(f'{universe_name}: no reference-positive TFs')
        ranked = {m:rank_edges(d,base,genes,seed) for m,d in frames.items()}
        counts = {m:d.groupby('Gene1').size().to_dict() for m,d in ranked.items()}
        max_common = set.intersection(*(set(tf for tf in base if c.get(tf,0)>=max(budgets))
                                        for c in counts.values()))
        universes.append({'universe':universe_name,'gene_count':len(genes),
                          'base_tf_count':len(base),'reference_edges':len(r),
                          'full_reference_tf_count':int(ref.Gene1.nunique()),
                          'shared_fixed_max_budget_tf_count':len(max_common)})
        for gene in sorted(genes):
            cohorts.append({'universe':universe_name,'type':'candidate_gene','k':0,'TF_or_gene':gene})
        for k in budgets:
            eligible = {m:{tf for tf in base if c.get(tf,0)>=k} for m,c in counts.items()}
            common = set.intersection(*eligible.values())
            for method in METHODS:
                coverages.append({'universe':universe_name,'k':k,'method':method,
                   'base_tf_count':len(base),'eligible_tf_count':len(eligible[method]),
                   'coverage':len(eligible[method])/len(base),'common_tf_count':len(common),
                   'common_coverage':len(common)/len(base),
                   'full_reference_tf_count':int(ref.Gene1.nunique()),
                   'coverage_vs_full_reference':len(eligible[method])/ref.Gene1.nunique()})
            for cohort_name, tfset in [('budget_specific_common',common),
                                       ('fixed_common_at_max_budget',max_common)]:
                for tf in sorted(tfset):
                    cohorts.append({'universe':universe_name,'type':cohort_name,'k':k,'TF_or_gene':tf})
                if not tfset:
                    continue
                for method, ranked_df in ranked.items():
                    sub = ranked_df[(ranked_df['rank']<=k) & ranked_df.Gene1.isin(tfset)].copy()
                    predicted = sub.groupby('Gene1').Gene2.agg(set).to_dict()
                    rows = []
                    for tf in sorted(tfset):
                        s, truth = predicted[tf], targets[tf]
                        assert len(s)==k
                        hits = len(s & truth)
                        row = {'universe':universe_name,'cohort':cohort_name,'k':k,
                               'method':method,'TF':tf,'pred_total':k,'gt_total':len(truth),
                               'hits':hits,'precision':hits/k,'recall':hits/len(truth),
                               'f1':2*hits/(k+len(truth))}
                        per_tf.append(row); rows.append(row)
                    z = pd.DataFrame(rows)
                    summaries.append({'universe':universe_name,'cohort':cohort_name,'k':k,
                          'method':method,'n_tfs':len(tfset),'base_tf_count':len(base),
                          'macro_precision':float(z.precision.mean()),
                          'macro_recall':float(z.recall.mean()),'macro_f1':float(z.f1.mean()),
                          'method_coverage':len(eligible[method])/len(base),
                          'cohort_coverage':len(tfset)/len(base)})
            # Save edge-level provenance once, for the maximum required budget.
            if k==max(budgets):
                for method,d in ranked.items():
                    top=d[d['rank']<=k].copy()
                    top['method']=method;top['universe']=universe_name
                    top['reference_hit']=[b in targets[a] for a,b in zip(top.Gene1,top.Gene2)]
                    selected_edges.append(top.drop(columns='tie_key'))
    return {'summary':pd.DataFrame(summaries),'per_tf':pd.DataFrame(per_tf),
            'coverage':pd.DataFrame(coverages),'cohorts':pd.DataFrame(cohorts),
            'selected_edges':pd.concat(selected_edges,ignore_index=True),
            'universes':pd.DataFrame(universes)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',default='hESC')
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--token',type=Path,required=True)
    p.add_argument('--attention',type=Path,required=True)
    p.add_argument('--hidden',type=Path,required=True)
    p.add_argument('--legacy-source',type=Path,default=REPO/'plots/fig04b_tf_f1_hESC.py')
    p.add_argument('--budgets',type=int,nargs='+',default=[20,50,100])
    p.add_argument('--seed',type=int,default=42)
    p.add_argument('--out',type=Path,required=True,help='New output directory for CSV/JSON files')
    args=p.parse_args()
    if min(args.budgets)<=0:raise ValueError('Budgets must be positive')
    if args.out.exists():raise FileExistsError('Use a new output directory')
    paths=dict(zip(METHODS,[args.token,args.attention,args.hidden]))
    ref,ref_info=read_edges(args.reference,False)
    frames={};files=[ref_info]
    for method,path in paths.items():
        frames[method],info=read_edges(path,True)
        info['method']=method;files.append(info)
    old,old_per_tf=legacy(args.reference,paths,args.legacy_source)
    output=evaluate(ref,frames,sorted(set(args.budgets)),args.seed)
    output['legacy_summary']=pd.DataFrame(old)
    output['legacy_per_tf']=old_per_tf
    protocol={'dataset':args.dataset,'reference':'user-supplied reference network',
      'per_tf_budgets':sorted(set(args.budgets)),'seed':args.seed,
      'ranking':'descending absolute EdgeWeight, independent SHA256(seed,source,target) tie-break',
      'new_selection':'No global edge cap; no reference F1 selection; unique directed pairs; no self edges',
      'primary':f'shared_export_universe / budget_specific_common / k={min(args.budgets)}',
      'fixed_cohort_sensitivity':'same TF intersection at maximum requested K for all K',
      'shared_gene_limitation':'Shared observed export endpoints proxy gene support; independent vocabulary metadata not recovered',
      'coverage_denominator':'all reference-positive TFs in the specified gene universe before method prediction-count filtering',
      'macro':'unweighted arithmetic mean of individual TF precision, recall and F1',
      'interpretation':'reference-conditioned recovery; absence from reference is not proof of biological falsehood',
      'legacy_plot_caveat':'Source sends all min_edges-eligible TFs to plotting; top100 is printed only',
      'legacy_source':{'path':str(args.legacy_source),'sha256':digest(args.legacy_source)},
      'input_files':files,'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__}
    args.out.mkdir(parents=True,exist_ok=False)
    for name,df in output.items():df.to_csv(args.out/(name+'.csv'),index=False)
    (args.out/'protocol.json').write_text(json.dumps(protocol,ensure_ascii=False,indent=2),encoding='utf-8')
    print(output['summary'].to_string(index=False))

if __name__=='__main__':main()
