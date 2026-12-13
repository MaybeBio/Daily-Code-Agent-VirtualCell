"""Reject mixed-direction figures and P values detached from their null draws."""
import importlib.util
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'upstream/dynamics'))
from run_fig06d_query_to_key import stats,hesc_rows
spec=importlib.util.spec_from_file_location('fig06d_plot_test',ROOT/'plots/fig06d_cross_dataset_grn_propagation.py')
plot=importlib.util.module_from_spec(spec);spec.loader.exec_module(plot)

def write_fixture(folder,alter=None):
    rows,draws,pooled=[],[],[]
    values=np.linspace(-.2,.2,200)
    names={'attn':'attn','COS_tok':'cos_tok','COS_hid':'cos_hid'}
    for dataset in plot.DATASETS:
        for network in names:
            obs=.1
            rows.append({'dataset':dataset,'network':network,'density':10000,'transient_spearman':obs,
                         'n_lags':8,'orientation':plot.ORIENTATION,**stats(obs,values)})
            draws.extend({'dataset':dataset,'representation':names[network],'density':10000,'rewiring_index':i,
                          'rewired_spearman':float(v),'orientation':plot.ORIENTATION} for i,v in enumerate(values,1))
        pvalues=np.tile(values,3)
        pooled.append({'dataset':dataset,'density':10000,'null_mean':pvalues.mean(),'null_q05':np.quantile(pvalues,.05),
                       'null_q95':np.quantile(pvalues,.95),'n_null':600,'orientation':plot.ORIENTATION})
    frames={'fig06d_source_data.csv':pd.DataFrame(rows),'fig06d_rewired_draws.csv':pd.DataFrame(draws),'fig06d_pooled_null.csv':pd.DataFrame(pooled)}
    if alter:alter(frames)
    for name,frame in frames.items():frame.to_csv(folder/name,index=False)
    manifest={'orientation':plot.ORIENTATION,'n_lags':8,'n_null_per_representation':200,
              'csv_sha256':{n:hashlib.sha256((folder/n).read_bytes()).hexdigest() for n in frames}}
    (folder/'fig06d_manifest.json').write_text(json.dumps(manifest))

class Fig6dDirectionTests(unittest.TestCase):
    def test_P_counts_ties_and_uses_plus_one_correction(self):
        values=np.array([.1]*2+[0.]*198)
        self.assertEqual(stats(.1,values)['empirical_p_greater'],3/201)
        self.assertEqual(stats(.2,values)['empirical_p_greater'],1/201)

    def test_refuses_missing_or_nonfinite_null_draws(self):
        for values in (np.zeros(199),np.r_[np.zeros(199),np.nan]):
            with self.assertRaises(ValueError):stats(.1,values)

    def test_accepts_matched_query_to_key_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);write_fixture(folder)
            frame,null=plot.load_verified(folder)
            self.assertEqual((len(frame),len(null)),(18,6))

    def test_rejects_untracked_csv_edit(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);write_fixture(folder)
            with (folder/'fig06d_source_data.csv').open('a') as f:f.write('\n')
            with self.assertRaisesRegex(ValueError,'Changed Fig. 6d source CSV'):plot.load_verified(folder)

    def test_rejects_mixed_orientation_even_with_updated_hashes(self):
        def alter(frames):frames['fig06d_source_data.csv'].loc[0,'orientation']='key_to_query_primary'
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);write_fixture(folder,alter)
            with self.assertRaisesRegex(ValueError,'Legacy/mixed orientation'):plot.load_verified(folder)

    def test_rejects_P_detached_from_raw_null_even_when_count_matches(self):
        def alter(frames):
            frame=frames['fig06d_source_data.csv'];frame.loc[0,'empirical_p_greater']=1/201;frame.loc[0,'exceedance_count']=0
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);write_fixture(folder,alter)
            with self.assertRaisesRegex(ValueError,'summary/P does not match raw draws'):plot.load_verified(folder)

    def test_rejects_unknown_dataset_even_when_row_count_matches(self):
        def alter(frames):frames['fig06d_source_data.csv'].loc[0,'dataset']='unknown'
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);write_fixture(folder,alter)
            with self.assertRaisesRegex(ValueError,'dataset/representation'):plot.load_verified(folder)

if __name__=='__main__':unittest.main()
