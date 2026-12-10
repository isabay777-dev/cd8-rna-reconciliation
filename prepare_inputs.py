"""Prepare RNA-only H5AD and metadata inputs for exact barcode matching."""
import csv
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

def prepare(data_dir: Path, work_dir: Path):
    base = data_dir
    dest = work_dir
    prefix = 'GSE278692_HNSCC_CD8TIL_'
    # The raw barcode column has an empty CSV header. pandas calls it Unnamed: 0.
    frame = pd.read_csv(base/(prefix+'metadata.csv.gz'), usecols=['Unnamed: 0','patient','nCount_RNA'])
    assert frame['Unnamed: 0'].is_unique and not frame.isna().any().any()
    meta = {key:(donor,int(n)) for key,donor,n in frame[['Unnamed: 0','patient','nCount_RNA']].itertuples(index=False,name=None)}
    donors = {v:'D'+str(i+1) for i,v in enumerate(sorted({v[0] for v in meta.values()}))}
    with h5py.File(base/(prefix+'AData.h5ad'),'r') as h:
        genes = h['var'][h['var'].attrs['_index']].asstr()[:]
        ids = h['obs/barcode'].asstr()[:]
        observed = h['obs/nCount_RNA'][:]
        x = h['X']
        assert x.attrs['encoding-type']=='csr_matrix'
        data = x['data'][:]
        assert np.all(np.isfinite(data)) and np.all(data>=0) and np.all(data==np.floor(data))
        matrix = csr_matrix((data,x['indices'][:],x['indptr'][:]),shape=tuple(x.attrs['shape']))
        assert matrix.shape==(len(ids),len(genes)) and len(set(ids))==len(ids)
        assert all(k in meta and meta[k][1]==n for k,n in zip(ids,observed))
        sums=np.asarray(matrix.sum(axis=1,dtype=np.float64)).ravel()
        assert np.all(sums==np.floor(sums))
    with (dest/'cells.tsv').open('x') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(['barcode','donor','nCount_RNA','x_total'])
        for k,s in zip(ids,sums):
            group,n=meta[k]
            out.writerow([k,donors[group],n,int(s)])
    with (dest/'genes.txt').open('x') as f:
        f.writelines(g+'\n' for g in genes)
    print('RNA input prepared:',len(ids),'observations,',len(genes),'features,',len(set(genes)),'distinct feature names')
