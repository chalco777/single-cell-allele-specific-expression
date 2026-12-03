from pathlib import Path
import os,sys,json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'.envs/v3-report-libs'))
os.environ['MPLCONFIGDIR']=str(ROOT/'.mplconfig-cluster')
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import seaborn as sns
import pandas as pd
import numpy as np
S=ROOT/'benchmarks/results/cuomo_null_audit_20261105'
O=ROOT/'figures/calibracion_20261108'
O.mkdir(parents=True,exist_ok=True)
files=['null_macro_shared.csv','null_mechanisms_shared.csv','fdr_by_full_scenario.csv','null_recipe_map.csv']
manifest={}
for name in files:
 p=S/name;manifest[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();shutil.copy2(p,O/name)
macro=pd.read_csv(S/files[0]); null=pd.read_csv(S/files[1]); fdr=pd.read_csv(S/files[2]); recipe=pd.read_csv(S/files[3])
# All 19 methods, including the latest H (H_score_v1), on identical shared seed-20261102 counts.
assert macro.namespace.eq('shared').all() and null.namespace.eq('shared').all()
methods=macro[macro.subset.eq('basic')].method.tolist()
assert len(methods)==19 and 'H_score_v1' in methods and 'H' not in methods
labels={m:m.replace('daesc_','DAESC-').replace('scdali_','scDALI-').replace('_',' ') for m in methods}
labels['H_score_v1']='H'
laws=['basic_BB','static_donor_abnormality','dynamic_precision','capture_endpoints','state_capture_endpoints']
lawlabels=['Basic','Static donor\nabnormality','Dynamic\ndispersion','Capture\nendpoints','State-linked\nendpoints']
sns.set_theme(style='whitegrid',context='notebook',font_scale=1.0)
plt.rcParams.update({'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def finish(fig,name):
 fig.savefig(O/(name+'.png'),dpi=190,bbox_inches='tight',facecolor='white')
 fig.savefig(O/(name+'.pdf'),bbox_inches='tight')
 plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(12,8),sharey=True)
for ax,subset,title in zip(axes[:2],['basic','stress'],['Null genes: basic conditions','Null genes: stress conditions']):
 d=macro[macro.subset.eq(subset)].set_index('method').loc[methods].reset_index()
 d['y']=np.arange(19)
 sns.scatterplot(data=d,x=d.estimate*100,y='y',ax=ax,s=42,color='#176b87',legend=False)
 ax.errorbar(d.estimate*100,d.y,xerr=[(d.estimate-d.ci_low)*100,(d.ci_high-d.estimate)*100],fmt='none',ecolor='#176b87',capsize=2)
 ax.axvline(5,c='#b43a34',ls='--',lw=1.3)
 ax.set(title=title,xlabel='Rejections / attempted nulls (%)',ylabel='',xlim=(0,max(8,d.ci_high.max()*105)))
axes[0].set_yticks(range(19),[labels[m] for m in methods]);axes[0].invert_yaxis()
fig.suptitle('Type-I error calibration',fontsize=18,y=.98)
fig.subplots_adjust(top=.89,bottom=.1,left=.23,right=.98,wspace=.18)
finish(fig,'01_resumen_calibracion')
if '--figure1-only' in sys.argv:
 p=O/'manifest.json'
 saved=json.loads(p.read_text())
 saved.update(source_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),figure_1_panels=2,figure_1_title='Type-I error calibration')
 p.write_text(json.dumps(saved,indent=2))
 print('Updated figure 1 only; basic and stress calibration panels.',flush=True)
 sys.exit(0)
# Valid-only error rates; numerical availability remains in the saved audit tables.
d=null[null.metric.eq('type_i_valid_only')].copy()
assert len(d)==19*3*5 and not d.duplicated(['method','coverage','null_mechanism']).any()
norm=TwoSlopeNorm(vmin=0,vcenter=5,vmax=max(10,float(d.estimate.max()*100)))
fig,axes=plt.subplots(1,3,figsize=(19,9),sharey=False)
for j,(ax,c) in enumerate(zip(axes,[3,10,30])):
 z=d[d.coverage.eq(c)].pivot(index='method',columns='null_mechanism',values='estimate').reindex(index=methods,columns=laws)*100
 sns.heatmap(z,ax=ax,cmap='RdBu_r',norm=norm,annot=True,fmt='.1f',linewidths=.4,cbar=j==2,cbar_kws={'label':'Type-I error (%)'},yticklabels=[labels[m] for m in methods] if j==0 else False,xticklabels=lawlabels,annot_kws={'fontsize':9})
 ax.set(title=f'Nominal depth {c}',xlabel='',ylabel='')
 ax.tick_params(axis='x',rotation=25,labelsize=9)
fig.suptitle('Where is type-I error controlled?',fontsize=18,y=.99)
fig.subplots_adjust(top=.92,bottom=.12,left=.14,wspace=.08)
finish(fig,'02_mecanismos_y_profundidad')
gens=recipe.generator.tolist()
assert len(gens)==18 and len(fdr)==19*54
fig,axes=plt.subplots(3,1,figsize=(19,17),sharex=True)
for j,(ax,c) in enumerate(zip(axes,[3,10,30])):
 z=fdr[fdr.coverage.eq(c)].pivot(index='method',columns='generator',values='estimate').reindex(index=methods,columns=gens)*100
 sns.heatmap(z,ax=ax,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=0,vcenter=5,vmax=max(10,float(fdr.estimate.max()*100))),annot=True,fmt='.1f',linewidths=.3,cbar=True,cbar_kws={'label':'Family FDR (%)'},yticklabels=[labels[m] for m in methods],xticklabels=gens,annot_kws={'fontsize':8})
 ax.set(title=f'Nominal depth {c}',xlabel='',ylabel='')
 ax.tick_params(axis='y',rotation=0,labelsize=9)
axes[-1].tick_params(axis='x',rotation=45,labelsize=10)
fig.suptitle('FDR across all 54 full scenarios',fontsize=19,y=.995)
fig.subplots_adjust(top=.96,bottom=.08,left=.14,hspace=.25)
finish(fig,'03_fdr_escenarios')
macro.to_csv(O/'plotted_macro.csv',index=False)
null.to_csv(O/'plotted_null_mechanisms.csv',index=False)
fdr.to_csv(O/'plotted_fdr.csv',index=False)
summary=macro[macro.method.isin(['O','H_score_v1']) & macro.subset.isin(['basic','stress'])]
summary.to_csv(O/'cifras_resumen.csv',index=False)
fdr.groupby('method').estimate.agg(['mean','max']).to_csv(O/'fdr_resumen.csv')
null[null.metric.eq('invalid_fraction')].sort_values('estimate',ascending=False).to_csv(O/'fallos_numericos.csv',index=False)
manifest.update(python=sys.version,seaborn=sns.__version__,source_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),notes='All 19 methods incl. H (H_score_v1, H-dynamic-dispersion-cluster-score-v1) on identical shared seed-20261102 counts (paired); 200 family blocks; no new fits or simulations; figures carry no captions.')
(O/'manifest.json').write_text(json.dumps(manifest,indent=2))
print(summary.to_string(index=False),flush=True)
print('WORST INVALID',null[null.metric.eq('invalid_fraction')].groupby('method').estimate.max().sort_values(ascending=False).head(8).to_string(),flush=True)
print('FDR',fdr.groupby('method').estimate.agg(['mean','max']).to_string(),flush=True)
print('OUTPUT',O,flush=True)
