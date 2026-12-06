import h5py, pickle, numpy as np, pandas as pd, scipy.sparse as sp, sys, os

DATA='data'
with open(os.path.join(DATA,'gene2go_all.pkl'),'rb') as f:
    G2G=pickle.load(f)

def get_gene_names(name):
    resp = os.path.join(DATA, name, 'sceptre_input', 'response_ids.txt')
    if os.path.exists(resp):
        with open(resp) as f:
            return [ln.strip() for ln in f if ln.strip()]
    # observational datasets (no adapter): pull symbols directly from the raw source
    if name=='AD_Lau':
        import glob
        feat=sorted(glob.glob(os.path.join(DATA,'AD_Lau','GSM477','*_features.tsv.gz')))[0]
        return pd.read_csv(feat,sep='\t',header=None)[1].astype(str).tolist()
    if name=='covid_wilk':
        import anndata as ad
        a=ad.read_h5ad(os.path.join(DATA,'covid_wilk',
            'Single_cell_atlas_of_peripheral_immune_response_to_SARS_CoV_2_infection.h5ad'),
            backed='r')
        return [str(x) for x in a.var_names]
    # fallback for any legacy dataset that still relies on perturb_processed.h5ad
    p=os.path.join(DATA,name,'perturb_processed.h5ad')
    with h5py.File(p,'r') as f:
        var=f['var']
        gn=var['gene_name']
        if isinstance(gn,h5py.Group):  # new categorical
            cats=[c.decode() if isinstance(c,bytes) else str(c) for c in gn['categories'][:]]
            return [cats[c] for c in gn['codes'][:]]
        # old: codes referencing var/__categories/gene_name, OR plain strings
        if '__categories' in var and 'gene_name' in var['__categories']:
            cats=[c.decode() if isinstance(c,bytes) else str(c) for c in var['__categories']['gene_name'][:]]
            return [cats[c] for c in gn[:]]
        return [x.decode() if isinstance(x,bytes) else str(x) for x in gn[:]]

def build_go(name, thresh=0.1):
    gene_list=get_gene_names(name)
    # replicate: dict comp keeps first-occurrence order, only genes in gene2go
    genes=list({g:None for g in gene_list if g in G2G}.keys())
    n=len(genes)
    # binary gene x GO-term sparse matrix
    term_id={}
    rows=[]; cols=[]
    for i,g in enumerate(genes):
        for t in G2G[g]:
            j=term_id.setdefault(t,len(term_id))
            rows.append(i); cols.append(j)
    M=sp.csr_matrix((np.ones(len(rows),dtype=np.int32),(rows,cols)),shape=(n,len(term_id)))
    sizes=np.asarray(M.sum(axis=1)).ravel()           # |GO(g)|
    inter=(M @ M.T).toarray().astype(np.int64)        # |GO(gi) ∩ GO(gj)|
    union=sizes[:,None]+sizes[None,:]-inter           # |∪|
    jac=inter/union                                   # float64 Jaccard
    # emit in get_go_auto order: for g1: for g2: keep if > thresh
    src=[]; tgt=[]; imp=[]
    for i in range(n):
        keep=np.where(jac[i]>thresh)[0]
        gi=genes[i]
        for j in keep:
            src.append(gi); tgt.append(genes[j]); imp.append(jac[i,j])
    df=pd.DataFrame({'source':src,'target':tgt,'importance':imp})
    return df

if __name__=='__main__':
    name=sys.argv[1]
    thresh=float(sys.argv[3]) if len(sys.argv)>3 else 0.1
    out=sys.argv[2] if len(sys.argv)>2 else os.path.join(DATA,name,'go.csv')
    df=build_go(name, thresh=thresh)
    df.to_csv(out,index=False)
    print(f"{name}: thresh={thresh} genes_in_go={df['source'].nunique()} edges={len(df)} -> {out}")
