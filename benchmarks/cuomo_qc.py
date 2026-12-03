"""Reproducible descriptive Cuomo QC; no differential-ASE truth labels."""
from pathlib import Path
import json
import os
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'data/processed/cuomo'
F=ROOT/'figures'
OUT=ROOT/'benchmarks/results/cuomo_qc'
COLORS=['#0072B2','#E69F00','#009E73','#CC79A7']

def save(fig,name):
    F.mkdir(exist_ok=True)
    fig.savefig(F/f'fig_{name}_cuomo.pdf',bbox_inches='tight')
    fig.savefig(F/f'fig_{name}_cuomo.png',dpi=300,bbox_inches='tight')
    plt.close(fig)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    m=pd.read_csv(P/'cells.tsv',sep='\t');g=pd.read_csv(P/'genes.tsv',sep='\t')
    A=sparse.load_npz(P/'gene_alt.npz');D=sparse.load_npz(P/'gene_total.npz')
    # Slice exactly the same nonzero positions, rather than independently pairing sparse .data arrays.
    coo=D.tocoo();alt=np.asarray(A[coo.row,coo.col]).ravel();ratio=alt/coo.data
    rng=np.random.default_rng(20261029)
    chosen=rng.choice(len(ratio),min(500000,len(ratio)),replace=False)
    fig,ax=plt.subplots(2,2,figsize=(10,7))
    percell=np.asarray(D.sum(0)).ravel()
    for color,day in zip(COLORS,sorted(m.day.unique())):
        keep=m.day.eq(day).to_numpy()
        ax[0,0].hist(np.log10(1+percell[keep]),bins=45,histtype='step',label=f'{day} (n={keep.sum():,})',color=color)
    ax[0,0].set(xlabel='log10(1 + selected-SNP read observations / cell)',ylabel='Cells');ax[0,0].legend(fontsize=8)
    ax[0,1].hist(np.log10(coo.data[chosen]),bins=45,color=COLORS[0])
    ax[0,1].set(xlabel='log10(positive cell–SNP read count)',ylabel='Sampled observations')
    ax[1,0].hist(ratio[chosen],bins=np.linspace(0,1,51),color=COLORS[2])
    ax[1,0].set(xlabel='Observed ALT / total (positive totals only)',ylabel='Sampled observations')
    ax[1,1].hist(g.covered_donors,bins=np.arange(0,106,5),color=COLORS[1])
    ax[1,1].set(xlabel='Donors with coverage / selected SNP',ylabel='Genes')
    fig.suptitle(f'Cuomo: {len(m):,} cells, {m.donor.nunique()} biological donors, {len(g):,} coverage-qualified genes\nOne SNP per gene; counts denote read–SNP observations, not unique molecules',fontsize=11)
    fig.tight_layout();save(fig,'qc')
    cellcounts=pd.crosstab(m.donor,m.day).sort_index()
    cellcounts.to_csv(OUT/'donor_day_cells.tsv',sep='\t')
    fig,ax=plt.subplots(figsize=(12,4));bottom=np.zeros(len(cellcounts))
    for color,day in zip(COLORS,cellcounts.columns):
        ax.bar(np.arange(len(cellcounts)),cellcounts[day],bottom=bottom,color=color,label=day,width=1)
        bottom+=cellcounts[day]
    ax.set(xlabel='Biological donor (104; sorted labels)',ylabel='Metadata-matched cells');ax.legend(ncol=4)
    fig.tight_layout();save(fig,'donor_structure')
    # Independently selected example genes; static ASE is descriptive, not DAI truth.
    examples=['NMU','CPNE1','H19','IGF2']
    fig,axes=plt.subplots(1,4,figsize=(14,3.8))
    trajectory=[]
    for ax,symbol in zip(axes,examples):
        match=np.flatnonzero(g.gene_name.eq(symbol))
        if not len(match):ax.set_title(f'{symbol}: unavailable');ax.axis('off');continue
        i=match[0];y=A.getrow(i).toarray().ravel();n=D.getrow(i).toarray().ravel()
        t=pd.DataFrame(dict(donor=m.donor,pseudo=m.pseudo,y=y,n=n));t['bin']=pd.cut(t.pseudo,np.linspace(0,1,11),include_lowest=True,labels=False)
        agg=t.groupby(['donor','bin'],observed=True)[['y','n']].sum().reset_index();agg=agg[agg.n>=20]
        agg['ratio']=agg.y/agg.n
        for donor,z in agg.groupby('donor'):
            ax.plot((z.bin+.5)/10,z.ratio,alpha=.25,lw=.7,color=COLORS[0])
        ax.set(title=f'{symbol}: {agg.donor.nunique()} donors',xlabel='Published pseudotime',ylim=(-.02,1.02))
        ax.axhline(.5,color='grey',ls=':',lw=.7)
        trajectory.append(agg.assign(gene_name=symbol,gene_id=g.iloc[i].gene_id))
    axes[0].set_ylabel('ALT / total per donor × bin (≥20 reads)')
    fig.suptitle('Unscreened counts; donor orientation retained; descriptive trajectories',y=1.03,fontsize=10)
    fig.tight_layout();save(fig,'pseudotime_examples')
    if trajectory:pd.concat(trajectory).to_csv(OUT/'example_trajectories.tsv',sep='\t',index=False)
    (OUT/'summary.json').write_text(json.dumps(dict(cells=len(m),donors=m.donor.nunique(),genes=len(g),
        positive_selected_cell_snp_observations=int(len(ratio)),sampled_histogram_observations=len(chosen),
        selected_read_snp_observations=int(D.sum()),endpoint_fraction_positive=float(np.mean((ratio==0)|(ratio==1))),
        caveat='Descriptive source counts before monoallelic genotype-QC surrogate. No absolute real-data false-positive labels.'),indent=2)+'\n')

if __name__=='__main__':main()
