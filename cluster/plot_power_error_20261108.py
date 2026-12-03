"""Saved-result power plots. Prefer detailed latest-v3 H; explicit shared-count fallback."""
from pathlib import Path
import os,sys,json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'.envs/v3-report-libs'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig-power'))
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns
import numpy as np
import pandas as pd
S=ROOT/'benchmarks/results/cuomo_null_audit_20261105'
V=ROOT/'benchmarks/results/v3_publication'
O=ROOT/'figures/calibracion_20261108'
O.mkdir(parents=True,exist_ok=True)
sources={}
def read(p):
 sources[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 return pd.read_parquet(p) if p.suffix=='.parquet' else pd.read_csv(p)
audit=read(S/'power_joint_blocks.csv')
methods=audit.query('metric == "family_bh" and subset == "all"').method.tolist()
assert len(methods)==19 and 'H_score_v1' in methods and 'H' not in methods
labels={m:m.replace('daesc_bb','DAESC-BB').replace('daesc_mix','DAESC-Mix').replace('scdali','scDALI').replace('_',' ') for m in methods}
labels['H_score_v1']='H'
full=(V/'power/family_power.parquet').exists() and (V/'H_score/power/family_power.parquet').exists()
reuse_plotted='--from-plotted' in sys.argv
if reuse_plotted:
 previous=json.loads((O/'power_manifest.json').read_text())
 sources=previous['source_sha256']
 mode=previous['mode']
 namespace=previous['simulation_namespace']
 power=pd.read_csv(O/'04_power_plotted.csv')
 trade=pd.read_csv(O/'05_power_error_plotted.csv')
 full=bool(previous['effect_specific_available'])
 assert set(trade.method)==set(methods) and len(trade)==19
else:
 rng=np.random.default_rng(20261108)
 weights=rng.multinomial(200,np.full(200,1/200),size=5000)
 if full:
  # All 19 methods, including the latest H (H_score_v1), on the identical shared seed-20261102 counts.
  shared=read(V/'power/family_power.parquet')
  assert 'H' not in set(shared.method) and shared.method.eq('H_score_v1').any()
  p=shared[shared.metric.eq('family_bh')].copy()
  p=p[~p.generator.isin(['variance_only','capture_confounded'])].copy()
  p['effect_size']=p.effect_size.astype(str)
  assert p.complete_family.all()
  assert set(p.effect_size)=={'all','0.25','0.5','0.8'}
  assert not p.duplicated(['method','coverage','generator','family','effect_size']).any()
  assert p.groupby(['method','coverage','effect_size']).size().eq(3200).all()
  records=[]
  for (m,e),z in p.groupby(['method','effect_size']):
   for depth in ['all',3,10,30]:
    zz=z if depth=='all' else z[z.coverage.eq(depth)]
    x=zz.groupby('family').family_power.mean().reindex(range(200))
    assert x.notna().all()
    b=weights@x.to_numpy()/200
    records.append(dict(method=m,coverage=str(depth),effect_size=e,power=x.mean(),ci_low=np.quantile(b,.025),ci_high=np.quantile(b,.975),
      family_blocks=200,scenario_families=len(zz),ci_method='5000 joint family-index block bootstrap draws'))
  power=pd.DataFrame(records)
  namespace='All 19 methods on identical simulated counts (seed 20261102); H = latest H_score_v1. Paired comparison.'
  mode='shared_counts_paired'
  fdr=read(S/'fdr_by_full_scenario.csv')
 else:
  power=audit[audit.metric.eq('family_bh') & audit.subset.isin(['all','coverage_3','coverage_10','coverage_30'])].copy()
  power['coverage']=power.subset.str.replace('coverage_','',regex=False)
  power['effect_size']='all'
  namespace='Shared counts, seed 20261102 for all methods, including active v3 H_score_v1; not H fresh-count validation.'
  mode='shared_count_fallback'
  fdr=read(S/'fdr_by_full_scenario.csv')
  assert len(power)==76
 # Pair the same 16 signal-bearing generators for x and y; omit two all-null stress scenarios from trade-off.
 mixed=fdr[~fdr.generator.isin(['variance_only','capture_confounded'])].copy()
 assert len(mixed)==19*48 and not mixed.duplicated(['method','coverage','generator']).any()
 trade=power[power.effect_size.eq('all') & power.coverage.eq('all')].copy()
 risk=mixed.groupby('method').estimate.agg(fdr='mean',worst_scenario_fdr='max').reset_index()
 trade=trade.merge(risk,on='method',validate='one_to_one')
 assert len(trade)==19
 power['simulation_namespace']=namespace
 trade['simulation_namespace']=namespace
 power.to_csv(O/'04_power_plotted.csv',index=False)
 trade.to_csv(O/'05_power_error_plotted.csv',index=False)
 mixed.to_csv(O/'05_fdr_input_mixed_scenarios.csv',index=False)
 shutil.copy2(S/'power_joint_blocks.csv',O/'power_joint_blocks.csv')
sns.set_theme(style='white',context='notebook')
plt.rcParams.update({'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
 fig.savefig(O/(name+'.png'),dpi=180,bbox_inches='tight',facecolor='white')
 fig.savefig(O/(name+'.pdf'),bbox_inches='tight')
 plt.close(fig)
if not reuse_plotted:
 if full:
  fig,axes=plt.subplots(1,3,figsize=(15,9))
  for j,(ax,c) in enumerate(zip(axes,[3,10,30])):
   z=power[power.coverage.eq(str(c)) & power.effect_size.ne('all')].pivot(index='method',columns='effect_size',values='power').reindex(index=methods,columns=['0.25','0.5','0.8'])*100
   sns.heatmap(z,ax=ax,cmap='YlGnBu',vmin=0,vmax=100,annot=True,fmt='.1f',linewidths=.5,cbar=True,cbar_kws={'label':'Recall (%)'},yticklabels=[labels[m] for m in methods] if j==0 else False,xticklabels=['0.25','0.50','0.80'])
   ax.set(title=f'Nominal depth {c}',xlabel='True effect size',ylabel='')
  fig.suptitle('Recall by effect size and depth',fontsize=18)
  fig.subplots_adjust(left=.17,bottom=.16,top=.91,wspace=.2)
  name='04_power_by_effect_and_depth'
 else:
  fig,ax=plt.subplots(figsize=(9,9))
  z=power[power.coverage.ne('all')].pivot(index='method',columns='coverage',values='power').reindex(index=methods,columns=['3','10','30'])*100
  sns.heatmap(z,ax=ax,cmap='YlGnBu',vmin=0,vmax=100,annot=True,fmt='.1f',linewidths=.5,cbar_kws={'label':'Recall (%)'},yticklabels=[labels[m] for m in methods])
  ax.set(title='True-signal recovery by depth',xlabel='Nominal depth',ylabel='')
  fig.subplots_adjust(left=.27,bottom=.19,top=.91)
  name='04_power_by_depth_shared_counts'
 save(fig,name)
# One point per method; short numbered callouts and a side key avoid crossing labels.
fig,ax=plt.subplots(figsize=(15,9))
fig.subplots_adjust(left=.08,right=.66,bottom=.23,top=.88)
palette=dict(zip(methods,sns.color_palette('husl',19)))
trade['fdr_percent']=trade.fdr*100
trade['power_percent']=trade.power*100
sns.scatterplot(data=trade,x='fdr_percent',y='power_percent',hue='method',palette=palette,s=65,ax=ax,legend=False,edgecolor='white',linewidth=.7)
ax.errorbar(trade.fdr_percent,trade.power_percent,yerr=[(trade.power-trade.ci_low)*100,(trade.ci_high-trade.power)*100],fmt='none',ecolor='#777777',alpha=.6,capsize=2,zorder=0)
ax.axvline(5,color='#b43a34',ls='--',lw=1.5)
ax.axvspan(0,5,color='#dcefdc',alpha=.35,zorder=-1)
ax.set(xlim=(0,max(10,trade.fdr_percent.max()*1.1)),ylim=(max(0,trade.power_percent.min()-7),min(100,trade.power_percent.max()+8)),
 xlabel='Mean family FDR across 48 signal-bearing scenarios (%)',ylabel='Recall (%)')
ax.grid(alpha=.18)
ordered=trade.sort_values('power',ascending=False).reset_index(drop=True)
fig.canvas.draw()
points=ax.transData.transform(ordered[['fdr_percent','power_percent']].to_numpy())
boxes=[]
for k,(_,r) in enumerate(ordered.iterrows()):
 point=points[k]; chosen=None
 for radius in [15,23,32,44,58,74]:
  for angle in np.linspace(0,2*np.pi,24,endpoint=False):
   pos=point+radius*np.array([np.cos(angle),np.sin(angle)])
   box=(pos[0]-10,pos[1]-8,pos[0]+10,pos[1]+8)
   collision=any(not(box[2]<bb[0] or box[0]>bb[2] or box[3]<bb[1] or box[1]>bb[3]) for bb in boxes)
   other=any(np.linalg.norm(pos-q)<15 for q in points)
   inside=ax.bbox.x0+10<pos[0]<ax.bbox.x1-10 and ax.bbox.y0+10<pos[1]<ax.bbox.y1-10
   if not collision and not other and inside:
    chosen=pos;break
  if chosen is not None:break
 assert chosen is not None,'Cannot place an unambiguous point label'
 boxes.append((chosen[0]-10,chosen[1]-8,chosen[0]+10,chosen[1]+8))
 offset=(chosen-point)*72/fig.dpi
 ax.annotate(str(k+1),xy=(r.fdr_percent,r.power_percent),xytext=offset,textcoords='offset points',ha='center',va='center',fontsize=9,color='#222222',
  bbox=dict(boxstyle='round,pad=.1',fc='white',ec='none',alpha=.9),arrowprops=dict(arrowstyle='-',color='#777777',lw=.7))
table_ax=fig.add_axes([.70,.23,.29,.65])
table_ax.set_axis_off()
for x,label,align in [(0.,'Method','left'),(.78,'Recall','right'),(1.,'FDR','right')]:
 table_ax.text(x,1.,label,ha=align,va='baseline',fontsize=11,weight='bold',transform=table_ax.transAxes)
for k,(_,r) in enumerate(ordered.iterrows()):
 yy=(.845-k*.030-.23)/.65
 for x,text,align in [(0.,f'{k+1:2d}. {labels[r.method]}','left'),(.78,f'{r.power_percent:5.2f}%','right'),(1.,f'{r.fdr_percent:5.2f}%','right')]:
  table_ax.text(x,yy,text,ha=align,va='baseline',fontsize=9,family='monospace',color='#222222',transform=table_ax.transAxes)
fig.suptitle('Recall vs FDR',fontsize=19,y=.96)
save(fig,'05_power_vs_fdr'+('' if full else '_shared_counts'))
notes='# Power and error figures\n\n'
notes+='Mode: '+mode+'\n\n'+namespace+'\n\n'
notes+='Power is TP/(TP+FN), after BH within each 13-feature family at q=0.05. A failed fit is a missed signal.\n\n'
notes+='Power and FDR in the scatter average the same 48 mixed scenarios: 16 generators at 3 depths, 200 families each. The two all-null stress scenarios have no recall and are excluded from both axes of this plot. Do not compare its mean FDR directly to the earlier mean over all 54 scenarios.\n\n'
notes+='Upper-left is desirable only while maintaining useful error control. The 5% reference is a nominal target, not proof of calibration. A point left of it is not automatically best, and averages can hide failures. Figure 3 must remain alongside it.\n\n'
if not full:
 notes+='BLOCKED: the local audit only supplies power averaged across effects. It is mathematically impossible to recover the separate 0.25/0.5/0.8 rates from these averages. Skyriver hostname resolution failed even outside the sandbox. No effect-specific figure and no latest fresh-count H power figure were fabricated.\n\n'
 notes+='The active H revision in these two figures is H_score_v1, on shared seed-20261102 counts, consistently on both axes. Figures 1–3 instead use its fresh seed-20261104 validation. These sources are explicitly distinct.\n\n'
 notes+='To complete the requested detailed figure, obtain benchmarks/results/v3_publication/power/family_power.parquet and benchmarks/results/v3_publication/H_score/power/family_power.parquet from Skyriver, place them at the same project-relative paths, and rerun this script. It will replace H with fresh-count power and FDR, restrict H to comparable strata 0–53, and produce 04_power_by_effect_and_depth plus 05_power_vs_fdr. No new model fits or simulations are needed.\n\n'
notes+='H is the latest revision only (H_score_v1, H-dynamic-dispersion-cluster-score-v1), run on the same seed-20261102 counts as the other 18 methods (job 1535624). The legacy H is excluded. The separate fresh-count H run (seed 20261104) is an independent validation and is not plotted here.\n\n'
notes+='Current figures: 04_power_by_effect_and_depth.png/.pdf and 05_power_vs_fdr.png/.pdf. Files with shared_counts in their names are older averaged-effect versions and are superseded by these figures.\n\n'
notes+='Input files are SHA256-recorded in power_manifest.json. Exact plot values are in 04_power_plotted.csv and 05_power_error_plotted.csv.\n'
(O/'POWER_NOTES.md').write_text(notes)
(O/'power_manifest.json').write_text(json.dumps(dict(mode=mode,source_sha256=sources,python=sys.version,seaborn=sns.__version__,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),new_fits=0,new_simulations=0,method_count=19,effect_specific_available=full,simulation_namespace=namespace),indent=2))
print('MODE',mode,flush=True)
print(trade[['method','power','fdr','worst_scenario_fdr']].sort_values('power',ascending=False).to_string(index=False),flush=True)
print('Saved figures in',O,flush=True)
