"""Stream Cuomo expression counts for a reproducible total-expression-only embedding."""
from pathlib import Path
import heapq,json,zipfile,time
import os
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('NUMBA_NUM_THREADS','4')
import numpy as np
import pandas as pd
import h5py
from sklearn.decomposition import PCA

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'data/processed/cuomo'

def main():
    meta=pd.read_csv(P/'cells.tsv',sep='\t');genes=pd.read_csv(P/'genes.tsv',sep='\t')
    names=meta.cell_name.tolist();scale=1e4/meta.total_counts_endogenous.to_numpy(dtype=float)
    selected=set(genes.gene_id);heap=[];record=[];nseen=0;began=time.perf_counter()
    handle=h5py.File(P/'expression_selected.h5','w')
    with zipfile.ZipFile(ROOT/'data/raw/zenodo_3625024/raw_counts.csv.zip') as z:
        with z.open('raw_counts.csv') as stream:
            reader=pd.read_csv(stream,index_col=0,usecols=['Unnamed: 0']+names,
                dtype={name:np.float32 for name in names},chunksize=64)
            for chunk in reader:
                chunk=chunk[names]
                raw=chunk.to_numpy(dtype=np.float32);normalized=np.log1p(raw*scale[None,:]).astype(np.float32)
                for i,label in enumerate(chunk.index):
                    nseen+=1;gene=str(label).split('_')[0]
                    row=normalized[i]
                    if gene in selected:
                        handle.create_dataset(gene,data=row,compression='gzip');record.append(gene)
                    if row.mean()>.05 and not any(tag in str(label) for tag in ['MT-','ERCC-']):
                        value=float(row.var())
                        item=(value,gene,row.copy())
                        if len(heap)<1000:heapq.heappush(heap,item)
                        elif value>heap[0][0]:heapq.heapreplace(heap,item)
                if nseen%640==0:print('expression rows',nseen,flush=True)
    handle.close()
    heap=sorted(heap,key=lambda x:(x[0],x[1]),reverse=True)
    X=np.stack([r[2] for r in heap],axis=1)
    # Center and scale each selected variable log-expression feature.
    X=(X-X.mean(0))/np.maximum(X.std(0),1e-3)
    pca=PCA(n_components=30,svd_solver='randomized',random_state=20261029)
    pcs=pca.fit_transform(X)
    np.savez_compressed(P/'expression_pca.npz',X_pca=pcs,feature_id=np.array([r[1] for r in heap]),
                        explained_variance_ratio=pca.explained_variance_ratio_)
    import umap
    embedding=umap.UMAP(n_neighbors=15,min_dist=.3,random_state=20261029,n_jobs=1).fit_transform(pcs)
    pd.DataFrame(dict(cell_id=names,UMAP1=embedding[:,0],UMAP2=embedding[:,1])).to_csv(P/'umap.tsv',sep='\t',index=False)
    (P/'expression_processing.json').write_text(json.dumps(dict(expression_rows=nseen,selected_genes_stored=len(record),
        variable_features=len(heap),cells=len(names),normalization='log1p(estimated expression counts / endogenous library total * 10000)',
        feature_selection='1000 largest log-normalized variances, without allele counts',
        pca_variance_explained=float(pca.explained_variance_ratio_.sum()),seconds=time.perf_counter()-began),indent=2)+'\n')

if __name__=='__main__':main()
