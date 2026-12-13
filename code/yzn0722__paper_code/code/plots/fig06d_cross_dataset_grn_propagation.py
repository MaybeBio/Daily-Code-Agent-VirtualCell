#!/usr/bin/env python3
"""Fig. 6d: plot only checksum-verified query->key results and matched nulls."""
from __future__ import annotations
import hashlib,json,sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATASETS=('hESC','hHep','mDC','mHSC-E','mHSC-GM','mHSC-L')
SERIES=(('attn','attn','#4EA3F1'),('COS_tok',r'cos$_{tok}$','#FF9A3D'),
        ('COS_hid',r'cos$_{hid}$','#AC99D2'))
ORIENTATION='query_to_key_primary'

def load_verified(outdir):
    manifest=json.loads((outdir/'fig06d_manifest.json').read_text())
    if manifest['orientation']!=ORIENTATION or manifest['n_lags']!=8 or manifest['n_null_per_representation']!=200:
        raise ValueError('Fig. 6d requires query->key, eight lags and 200 nulls per representation')
    for name,expected in manifest['csv_sha256'].items():
        if hashlib.sha256((outdir/name).read_bytes()).hexdigest()!=expected:
            raise ValueError('Changed Fig. 6d source CSV: '+name)
    frame=pd.read_csv(outdir/'fig06d_source_data.csv',float_precision='round_trip')
    null=pd.read_csv(outdir/'fig06d_pooled_null.csv',float_precision='round_trip')
    if len(frame)!=18 or frame.duplicated(['dataset','network']).any():
        raise ValueError('Expected exactly six datasets by three representations')
    expected={(ds,network) for ds in DATASETS for network,_,_ in SERIES}
    if set(zip(frame.dataset,frame.network))!=expected:
        raise ValueError('Unexpected or missing Fig. 6d dataset/representation')
    if len(null)!=6 or set(null.dataset)!=set(DATASETS) or null.dataset.duplicated().any():
        raise ValueError('Expected one pooled null per dataset')
    if not frame.density.eq(10000).all() or not frame.n_null.eq(200).all() or not frame.n_lags.eq(8).all() or not null.n_null.eq(600).all():
        raise ValueError('Mismatched density, lags or null counts')
    if not frame.orientation.eq(ORIENTATION).all() or not null.orientation.eq(ORIENTATION).all():
        raise ValueError('Legacy/mixed orientation rejected')
    if not np.isfinite(frame[['transient_spearman','empirical_p_greater']].to_numpy(float)).all():
        raise ValueError('Nonfinite observed scores or missing P values')
    if not np.allclose(frame.empirical_p_greater,(frame.exceedance_count+1)/201,rtol=0,atol=1e-14):
        raise ValueError('P values must match their null exceedance counts')
    draws=pd.read_csv(outdir/'fig06d_rewired_draws.csv',float_precision='round_trip')
    if len(draws)!=3600 or not draws.orientation.eq(ORIENTATION).all() or not draws.density.eq(10000).all() or draws.duplicated(['dataset','representation','rewiring_index']).any():
        raise ValueError('Missing, repeated or mixed-direction rewired draws')
    rep_names={'attn':'attn','COS_tok':'cos_tok','COS_hid':'cos_hid'}
    for row in frame.itertuples():
        part=draws[(draws.dataset==row.dataset)&(draws.representation==rep_names[row.network])]
        values=part.rewired_spearman.to_numpy(float)
        if len(values)!=200 or set(part.rewiring_index)!=set(range(1,201)) or not np.isfinite(values).all():
            raise ValueError('Exactly 200 indexed finite null draws are required')
        calculated=[values.mean(),*np.quantile(values,[.05,.95]),(1+np.sum(values>=row.transient_spearman))/201]
        if not np.allclose(calculated,[row.null_mean,row.null_q05,row.null_q95,row.empirical_p_greater],rtol=0,atol=1e-13):
            raise ValueError('Representation null summary/P does not match raw draws')
    for row in null.itertuples():
        values=draws.loc[draws.dataset==row.dataset,'rewired_spearman'].to_numpy(float)
        if not np.allclose([values.mean(),*np.quantile(values,[.05,.95])],[row.null_mean,row.null_q05,row.null_q95],rtol=0,atol=1e-13):
            raise ValueError('Pooled visual null does not match its 600 raw draws')
    return frame,null

def plot_results(outdir):
    outdir=Path(outdir);frame,null=load_verified(outdir)
    # Retain the original five displayed datasets; mDC remains in source tables.
    shown=[d for d in DATASETS if d!='mDC']
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans','Arial'],'font.size':16,'axes.labelsize':16,
                         'xtick.labelsize':14,'ytick.labelsize':14,'axes.linewidth':.8,
                         'svg.fonttype':'none','pdf.fonttype':42,'savefig.bbox':None,
                         'figure.dpi':100})
    fig,ax=plt.subplots(figsize=(7.0903194444,4.6632361111))
    x=np.arange(len(shown),dtype=float);spacing=.18;width=.155
    for offset,(network,label,color) in zip([-1.5*spacing,-.5*spacing,.5*spacing],SERIES):
        values=[float(frame[(frame.dataset==ds)&(frame.network==network)].transient_spearman.item()) for ds in shown]
        ax.bar(x+offset,values,width=width,color=color,alpha=.85,label=label)
    selected=null.set_index('dataset').loc[shown]
    means=selected.null_mean.to_numpy(float);lo=selected.null_q05.to_numpy(float);hi=selected.null_q95.to_numpy(float)
    ax.bar(x+1.5*spacing,means,width=width,color='#A8A8A8',alpha=.85,
           yerr=np.vstack([means-lo,hi-means]),
           error_kw={'ecolor':'#333333','elinewidth':1.,'capsize':3,'capthick':1.},label='Rewired null')
    ax.axhline(0,color='#AAAAAA',lw=.9)
    ax.set_xticks(x,shown);ax.set_ylabel(r'Spearman $\rho$',fontsize=16,labelpad=0)
    ax.spines[['top','right']].set_visible(False);ax.tick_params(length=0,labelsize=14)
    ax.tick_params(axis='x',pad=1);ax.grid(False)
    ax.legend(frameon=False,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.14),fontsize=16,
              handlelength=1.6,handletextpad=.5,columnspacing=.8,labelspacing=.3,borderaxespad=0)
    fig.subplots_adjust(left=.17,right=.985,top=.978,bottom=.26)
    fig.canvas.draw();scale=72/fig.dpi
    layout={'page_size_pt':(fig.get_size_inches()*72).tolist(),
            'axes_bounds_pt':[[v*scale for v in ax.get_window_extent().bounds]],
            'displayed_datasets':shown,'orientation':ORIENTATION,
            'null_whiskers':'pooled 5th–95th percentile, not biological-replicate uncertainty'}
    (outdir/'fig06d.layout.json').write_text(json.dumps(layout,indent=2)+'\n')
    fig.savefig(outdir/'fig06d_query_to_key.pdf',facecolor='white')
    fig.savefig(outdir/'fig06d_query_to_key.svg',facecolor='white')
    fig.savefig(outdir/'fig06d_query_to_key.png',dpi=600,facecolor='white')
    plt.close(fig)

def main():
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'upstream/dynamics'))
    from run_fig06d_query_to_key import main as run
    run()

if __name__=='__main__':main()
