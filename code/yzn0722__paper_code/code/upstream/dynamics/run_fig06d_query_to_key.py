#!/usr/bin/env python3
"""Recompute Fig. 6d with query->key edges and exact representation-specific P.

hESC is taken from the same validated JSON reports as Fig. 6c. Other datasets
are recomputed from frozen trajectories and network arrays. No scGPT inference
is repeated by this direction repair. All null draws and input hashes are saved.
"""
from __future__ import annotations
import argparse,hashlib,json,shutil,sys
from pathlib import Path
import numpy as np
import pandas as pd
from run_weighted_grn_propagation import (load_grn,normalize_incoming,score_trajectory,
                                         summarize_window,configuration_rewire,empirical_p)

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'plots'))
from fig06c_plot_density_hESC import load_reports,load_observed_with_lag_errors,ORIENTATION
DATASETS=('hESC','hHep','mDC','mHSC-E','mHSC-GM','mHSC-L')
NETWORKS={'attn':'output_att500','cos_tok':'output_emb500','cos_hid':'output_embhidden500'}
DENSITIES=(1000,5000,10000,20000,30000)
DISPLAY_NAMES={'attn':'attn','cos_tok':'COS_tok','cos_hid':'COS_hid'}

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def stats(observed,values):
    values=np.asarray(values,float)
    if values.shape!=(200,) or not np.isfinite(values).all():
        raise ValueError('Exactly 200 finite rewired scores are required per representation')
    return {'null_mean':float(values.mean()),'null_q05':float(np.quantile(values,.05)),
            'null_q95':float(np.quantile(values,.95)),'n_null':200,
            'exceedance_count':int(np.sum(values>=observed)),
            'empirical_p_greater':empirical_p(observed,values)}

def hesc_rows(folder):
    reports=load_reports(folder)
    observed=load_observed_with_lag_errors(folder,'none',reports)
    rows,draws=[],[]
    for rep in NETWORKS:
        report=reports[rep]
        for density in DENSITIES:
            block=report['analyses'][str(density)][ORIENTATION]['early']
            obs=float(observed[(observed.representation==rep)&(observed.density==density)].transient_spearman.iloc[0])
            null=block['windows']['transient']['rewired']['spearman']
            summary=stats(obs,null['null_values'])
            if abs(summary['empirical_p_greater']-null['empirical_p_greater'])>1e-14:
                raise ValueError('Stored hESC P does not reproduce its raw null draws')
            if density==10000:
                rows.append({'dataset':'hESC','network':DISPLAY_NAMES[rep],'density':density,
                             'transient_spearman':obs,'n_lags':8,'orientation':ORIENTATION,**summary})
                draws.extend({'dataset':'hESC','representation':rep,'density':density,'rewiring_index':i,
                              'rewired_spearman':float(v),'orientation':ORIENTATION}
                             for i,v in enumerate(null['null_values'],1))
    return rows,draws,reports

def capture_inputs(benchmark,trajectory_root,dataset,dest):
    dest.mkdir(parents=True,exist_ok=False)
    expr=benchmark/'input_process/CHIP'/(dataset+'_chip_matched-ExpressionData.csv')
    trajectory=trajectory_root/dataset/'early_mean_trajectory.npy'
    vocab=benchmark/'pre_scgpt/scGPT/scgpt_human/vocab.json'
    genes=[str(g).strip().upper() for g in pd.read_csv(expr,index_col=0,usecols=[0]).index]
    allowed=set(genes)&{str(g).strip() for g in json.loads(vocab.read_text())}
    index={g:i for i,g in enumerate(genes)}
    states=np.load(trajectory)
    if states.ndim!=2 or states.shape[1]!=len(genes) or states.shape[0]<10 or not np.isfinite(states).all():
        raise ValueError(dataset+': invalid/mismatched trajectory or fewer than eight lag pairs')
    shutil.copy2(trajectory,dest/'early_mean_trajectory.npy')
    (dest/'genes.json').write_text(json.dumps(genes)+'\n')
    sources={'expression':{'path':str(expr),'sha256':sha(expr)},
             'trajectory':{'path':str(trajectory),'sha256':sha(trajectory)},
             'vocab':{'path':str(vocab),'sha256':sha(vocab)},'networks':{}}
    arrays={}
    for rep,folder in NETWORKS.items():
        candidates=[p for p in (benchmark/'evl_omipath'/folder/'scgpt').glob('*.tsv')
                    if p.stem.lower()==('scgpt_'+dataset).lower()]
        if len(candidates)!=1:raise ValueError(dataset+'/'+rep+': expected one network TSV')
        path=candidates[0];edges=load_grn(path,allowed,index,30000)
        if len(edges)!=30000:raise ValueError(dataset+'/'+rep+': insufficient valid positive edges')
        arrays[rep+'_src']=edges.Gene1.map(index).to_numpy(np.int32)
        arrays[rep+'_dst']=edges.Gene2.map(index).to_numpy(np.int32)
        arrays[rep+'_raw']=edges.EdgeWeight.to_numpy(float)
        sources['networks'][rep]={'path':str(path),'sha256':sha(path)}
    np.savez_compressed(dest/'network_arrays.npz',**arrays)
    sources['captured_sha256']={p.name:sha(p) for p in dest.iterdir() if p.is_file()}
    sources['trajectory_shape']=list(states.shape)
    (dest/'input_provenance.json').write_text(json.dumps(sources,indent=2)+'\n')
    return sources

def score_captured(folder,dataset,seed):
    provenance=json.loads((folder/'input_provenance.json').read_text())
    for name,digest in provenance['captured_sha256'].items():
        if sha(folder/name)!=digest:raise ValueError('Captured input changed: '+name)
    states=np.load(folder/'early_mean_trajectory.npy')
    arrays=np.load(folder/'network_arrays.npz',allow_pickle=False)
    rows,draws,all_densities,lag_rows=[],[],[],[]
    for rep_index,rep in enumerate(NETWORKS):
        src,dst,raw=[arrays[rep+'_'+key] for key in ('src','dst','raw')]
        for density in DENSITIES:
            s,d,w=src[:density],dst[:density],raw[:density]
            lags=score_trajectory(states,s,d,normalize_incoming(d,w,states.shape[1]),.10)
            obs=summarize_window(lags,0,8)['spearman']
            if not np.isfinite(obs):raise ValueError('Nonfinite observed score')
            all_densities.append({'dataset':dataset,'network':DISPLAY_NAMES[rep],'density':density,
                                  'transient_spearman':obs,'n_lags':8,'orientation':ORIENTATION})
            if density!=10000:continue
            lag_rows.extend({'dataset':dataset,'representation':rep,**v} for v in lags[:8])
            rng=np.random.default_rng(seed+rep_index*1009)
            values=[]
            for i in range(200):
                rs,rd,rw,_=configuration_rewire(s,d,w,rng)
                null_lags=score_trajectory(states,rs,rd,normalize_incoming(rd,rw,states.shape[1]),.10)
                value=summarize_window(null_lags,0,8)['spearman']
                if not np.isfinite(value):raise ValueError('Nonfinite rewired score')
                values.append(value)
                draws.append({'dataset':dataset,'representation':rep,'density':10000,
                              'rewiring_index':i+1,'rewired_spearman':value,'orientation':ORIENTATION})
            rows.append({'dataset':dataset,'network':DISPLAY_NAMES[rep],'density':10000,
                         'transient_spearman':obs,'n_lags':8,'orientation':ORIENTATION,**stats(obs,values)})
        print('Completed '+dataset+'/'+rep,flush=True)
    return rows,draws,all_densities,lag_rows,provenance

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--benchmark-root',type=Path,default=Path('/mnt/10T/yzn/benchmark_GRN'))
    p.add_argument('--trajectory-root',type=Path)
    p.add_argument('--input-bundle',type=Path,help='Previously captured inputs for portable exact reproduction')
    p.add_argument('--hesc-json-dir',type=Path,required=True)
    p.add_argument('--outdir',type=Path,required=True)
    p.add_argument('--seed',type=int,default=20260924)
    p.add_argument('--plot-only',action='store_true')
    args=p.parse_args()
    if args.plot_only:
        from fig06d_cross_dataset_grn_propagation import plot_results
        plot_results(args.outdir);return
    if args.outdir.exists():raise FileExistsError('Use a new Fig. 6d output directory')
    args.outdir.mkdir(parents=True)
    rows,draws,reports=hesc_rows(args.hesc_json_dir)
    all_densities=[{'dataset':'hESC','network':DISPLAY_NAMES[rep],'density':k,
                    'transient_spearman':float(r['analyses'][str(k)][ORIENTATION]['early']['windows']['transient']['observed']['spearman']),
                    'n_lags':8,'orientation':ORIENTATION}
                   for rep,r in reports.items() for k in DENSITIES]
    inputs,lag_rows={},[]
    for index,dataset in enumerate(DATASETS[1:],1):
        if args.input_bundle:
            folder=args.input_bundle/dataset
        else:
            if args.trajectory_root is None:raise ValueError('--trajectory-root or --input-bundle is required')
            folder=args.outdir/'inputs'/dataset
            capture_inputs(args.benchmark_root,args.trajectory_root,dataset,folder)
        r,d,ad,l,prov=score_captured(folder,dataset,args.seed+index*100003)
        rows.extend(r);draws.extend(d);all_densities.extend(ad);lag_rows.extend(l);inputs[dataset]=prov
    data=pd.DataFrame(rows);null_draws=pd.DataFrame(draws)
    pooled=[]
    for dataset in DATASETS:
        values=null_draws.loc[null_draws.dataset==dataset,'rewired_spearman'].to_numpy(float)
        if len(values)!=600:raise ValueError('Expected 600 pooled null values per dataset')
        pooled.append({'dataset':dataset,'density':10000,'null_mean':float(values.mean()),
                       'null_q05':float(np.quantile(values,.05)),'null_q95':float(np.quantile(values,.95)),
                       'n_null':600,'orientation':ORIENTATION})
    data.to_csv(args.outdir/'fig06d_source_data.csv',index=False)
    null_draws.to_csv(args.outdir/'fig06d_rewired_draws.csv',index=False)
    pd.DataFrame(pooled).to_csv(args.outdir/'fig06d_pooled_null.csv',index=False)
    pd.DataFrame(all_densities).to_csv(args.outdir/'fig06d_all_densities.csv',index=False)
    pd.DataFrame(lag_rows).to_csv(args.outdir/'fig06d_lag_scores.csv',index=False)
    report={'orientation':ORIENTATION,'n_lags':8,'n_null_per_representation':200,
            'primary_density':10000,'datasets':list(DATASETS),'seed':args.seed,
            'p_value_definition':'(1 + count(null >= observed)) / (200 + 1), one-sided, unadjusted',
            'hesc_reports':{rep:{'sha256':sha(args.hesc_json_dir/('weighted_grn_propagation_'+rep+'.json')),
                                 'input_provenance':r.get('input_provenance')} for rep,r in reports.items()},
            'input_provenance':inputs,'script_sha256':sha(__file__),
            'csv_sha256':{p.name:sha(p) for p in args.outdir.glob('*.csv')},
            'python':sys.version,'numpy':np.__version__}
    (args.outdir/'fig06d_manifest.json').write_text(json.dumps(report,indent=2)+'\n')
    from fig06d_cross_dataset_grn_propagation import plot_results
    plot_results(args.outdir)
    print('PASS: six datasets recomputed; hESC exactly shared with Fig. 6c; all null draws and P values saved',flush=True)

if __name__=='__main__':main()
