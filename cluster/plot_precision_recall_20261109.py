"""Precision-recall by depth from saved curves; no model fits."""
from pathlib import Path
import os,sys,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'.envs/v3-report-libs'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig-power'))
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
V=ROOT/'benchmarks/results/v3_publication'
O=ROOT/'figures/calibracion_20261108'
O.mkdir(parents=True,exist_ok=True)
gens=['DAESC_BB','DAESC_Mix','scDALI','airpart','A','B','C','D','E','F','H','I','J','M','N','O']
allgens=gens+['variance_only','capture_confounded']
methods=pd.read_csv(ROOT/'benchmarks/results/cuomo_null_audit_20261105/power_joint_blocks.csv').query('metric == "family_bh" and subset == "all"').method.tolist()
assert len(methods)==19 and 'H_score_v1' in methods
sources={}
def read(p):
 sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 return pd.read_parquet(p)
reuse_plotted='--from-plotted' in sys.argv
if reuse_plotted:
 sources=json.loads((O/'06_precision_recall_manifest.json').read_text())['source_sha256']
 curves=pd.read_csv(O/'06_precision_recall_plotted.csv')
 assert set(curves.method)==set(methods)
 assert curves.groupby(['method','coverage']).ngroups==57
else:
 rows=[];summaries=[]
 for c in [3,10,30]:
  parts=[]
  for g in gens:
   d=read(V/f'power/roc_pr/coverage_{c}_{g}.parquet')
   # All 19 methods, including H (H_score_v1), on the identical shared seed-20261102 counts.
   z=d[d.invalid_policy.eq('invalid_as_p1')].copy()
   assert set(z.method)==set(methods)
   hz=z[z.method.eq('H_score_v1')]
   assert hz.method_version.eq('H-dynamic-dispersion-cluster-score-v1').all()
   assert hz.simulation_namespace.eq('legacy_confirmation_seed20261102').all()
   assert z.complete.all() and z.n_alternative.eq(600).all() and z.n_null.eq(2000).all()
   assert z.generator.eq(g).all() and z.coverage.eq(c).all()
   parts.append(z)
  data=pd.concat(parts,ignore_index=True)
  for m in methods:
   zz=data[data.method.eq(m)]
   assert zz.generator.nunique()==16
   groups=[z.sort_values('threshold').drop_duplicates('threshold') for _,z in zz.groupby('generator')]
   threshold=np.unique(np.concatenate([z.threshold.to_numpy() for z in groups]))
   tp=np.zeros(len(threshold),dtype=np.int64);fp=tp.copy()
   for z in groups:
    ix=np.searchsorted(z.threshold.to_numpy(),threshold,side='right')-1
    assert (ix>=0).all()
    tp+=z.tp.to_numpy(dtype=np.int64)[ix];fp+=z.fp.to_numpy(dtype=np.int64)[ix]
   assert tp[-1]==9600 and fp[-1]==32000 and tp[0]==0 and fp[0]==0
   assert (np.diff(tp)>=0).all() and (np.diff(fp)>=0).all()
   recall=tp/9600
   precision=np.divide(tp,tp+fp,out=np.ones(len(tp)),where=tp+fp>0)
   # Keep both sides of recall-grid crossings, to preserve threshold steps.
   ix=np.searchsorted(recall,np.linspace(0,1,1001),side='left')
   keep=np.unique(np.r_[0,len(tp)-1,ix,np.maximum(0,ix-1)])
   rows.extend(dict(method=m,coverage=c,threshold=threshold[i],tp=tp[i],fp=fp[i],recall=recall[i],precision=precision[i],n_alternative=9600,n_null=32000) for i in keep)
   ap=float(np.sum(np.diff(recall)*precision[1:]))
   summaries.append(dict(method=m,coverage=c,average_precision=ap,baseline=3/13,exact_threshold_points=len(threshold)))
  print('Completed depth',c,flush=True)
 curves=pd.DataFrame(rows);curves.to_csv(O/'06_precision_recall_plotted.csv',index=False)
 pd.DataFrame(summaries).to_csv(O/'06_average_precision.csv',index=False)
sns.set_theme(style='whitegrid',context='notebook')
plt.rcParams.update({'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
labels={m:m.replace('daesc_bb','DAESC-BB').replace('daesc_mix','DAESC-Mix').replace('scdali','scDALI').replace('_',' ') for m in methods}
labels['H_score_v1']='H'
palette=dict(zip(methods,sns.color_palette('tab20',19)))
fig,axes=plt.subplots(1,3,figsize=(17,8),sharey=True)
for ax,c in zip(axes,[3,10,30]):
 for m in methods:
  z=curves[curves.coverage.eq(c)&curves.method.eq(m)]
  ax.plot(z.recall,z.precision,color=palette[m],label=labels[m],lw=1.4,ls='--' if m.startswith(('daesc_', 'scdali_', 'airpart_')) else '-',alpha=.9)
 ax.axhline(3/13,color='#555555',lw=1,ls=':',label='Positive fraction: 3/13 (23.1%)')
 ax.set(title=f'Nominal coverage {c}',xlabel='Recall: fraction of true signals recovered',xlim=(0,1),ylim=(0,1.02))
 ax.grid(alpha=.2)
axes[0].set_ylabel('Precision: fraction of selected features that are true signals')
handles,legendlabels=axes[0].get_legend_handles_labels()
fig.legend(handles,legendlabels,loc='lower center',bbox_to_anchor=(.5,.0),ncol=5,frameon=False,fontsize=9)
fig.suptitle('Precision–recall across coverage',fontsize=19,y=.98)
fig.subplots_adjust(left=.07,right=.99,top=.88,bottom=.26,wspace=.12)
for ext in ['png','pdf']:
 fig.savefig(O/f'06_precision_recall_by_depth.{ext}',dpi=190,bbox_inches='tight',facecolor='white')
plt.close(fig)
notes="""# Precision–recall figure
Read left to right: nominal coverage 3, 10, 30. Each line is a method.
Existing methods (DAESC, scDALI, airpart) use dashed lines; all 12 new models use solid lines.
X: TP/(TP+FN). Y: TP/(TP+FP). Upper-right is desirable.
Curves vary a p-value selection threshold, not the BH q=0.05 decision used in figures 4–5.
At each depth, all 16 signal-containing generators contribute 600 signals and 2000 nulls each; the two entirely null generators are excluded.
The 3 effects are equally represented. The positive fraction is 3/13 = 23.08%; PR performance depends on this fraction.
Saved generator-specific cumulative TP/FP counts are pooled at every distinct saved threshold. Curves are sampled at both sides of a 1001-point recall grid for plotting; average precision uses the complete exact threshold union, not plotted subsampling.
Ties are included together. Invalid p-values receive p=1 and remain in the denominator; all features enter at the final threshold.
The initial precision=1 at recall=0 is the no-discovery plotting convention, not observed perfect performance.
All 19 methods, including H (H_score_v1 = H-dynamic-dispersion-cluster-score-v1), use the identical saved seed-20261102 counts. Paired curves; no confidence bands.
Inputs: benchmarks/results/v3_publication/power/roc_pr/coverage_{depth}_{generator}.parquet.
No new simulations or fits. Exact source hashes are recorded in 06_precision_recall_manifest.json.
"""
(O/'06_PRECISION_RECALL_NOTES.md').write_text(notes)
(O/'06_precision_recall_manifest.json').write_text(json.dumps(dict(source_sha256=sources,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seaborn=sns.__version__,method_count=19,depth_count=3,generators_per_depth=16,curve_count=57,new_fits=0,new_simulations=0,input_seed_all_methods=20261102),indent=2))
print('Verified 57 curves; 9600 positives and 32000 negatives per curve; 96 source files.',flush=True)
