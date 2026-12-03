"""Rebuild three descriptive Cuomo figures from saved tables; no model fitting."""
from pathlib import Path
import os
ROOT = Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.mplconfig'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import PercentFormatter
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd
import numpy as np
import hashlib, json

SRC = ROOT / 'source_tables'
summary = pd.read_csv(SRC / 'method_summary.csv')
rel = pd.read_csv(SRC / 'summary.csv')
conc = pd.read_csv(SRC / 'concordance.csv')
meta = pd.read_csv(SRC / 'methods.csv')
order = meta.method.tolist()
names = {'H_score_v1':'H', 'airpart_day':'airpart',
         'daesc_bb_linear':'DAESC-BB linear', 'daesc_bb_spline':'DAESC-BB spline',
         'daesc_mix_linear':'DAESC-Mix linear', 'daesc_mix_spline':'DAESC-Mix spline',
         'scdali_linear':'scDALI linear', 'scdali_rbf':'scDALI RBF', 'F':'F'}
labels = [names.get(m,m) for m in order]
full = summary.query("benchmark == 'pseudotime' and view == 'full'").set_index('method').loc[order]
frames = {v:pd.read_parquet(SRC / f'pseudotime_{v}.parquet') for v in
          ['full','training','heldout','reads_half','reads_quarter']}

def bh(p):
    p=np.asarray(p,float); n=len(p)
    if not n: return p
    ix=np.argsort(p); out=np.empty(n)
    out[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*n/np.arange(1,n+1))[::-1])[::-1])
    return out

checks=[]
def check(ok, message):
    if not bool(ok): raise AssertionError(message)
    checks.append(message)

# H_score_v1 is the active H within model generation v3. Never substitute legacy H.
H_HASH='864e5fa947a721a34b3431f4ddd13288ba107fad1e6d1ddb39d1e117ef9fb377'
check('H_score_v1' in order and 'H' not in order,'Active H_score_v1 retained; no legacy H slot')
PROJECT = ROOT.parents[1]
CALIBRATION = PROJECT/'figures/calibracion_20261108'
calibration_manifest_path = CALIBRATION/'manifest.json'
calibration_manifest = json.loads(calibration_manifest_path.read_text())
calibration_audit = json.loads((PROJECT/'benchmarks/results/cuomo_null_audit_20261105/manifest.json').read_text())
H_REVISION = 'H-dynamic-dispersion-cluster-score-v1'
check(calibration_audit['H_revision'] == H_REVISION and calibration_audit['H_revision_hash'] == H_HASH,
      'Cuomo H revision and hash match the calibration source audit')
calibration_sources = {k:v for k,v in calibration_manifest.items() if k.startswith('benchmarks/')}
check(len(calibration_sources) == 4, 'All four calibration source tables are identified')
for relative_path, expected_hash in calibration_sources.items():
    check(hashlib.sha256((PROJECT/relative_path).read_bytes()).hexdigest() == expected_hash,
          f'Calibration source hash verified: {relative_path}')
calibration_macro = pd.read_csv(PROJECT/'benchmarks/results/cuomo_null_audit_20261105/null_macro_shared.csv')
check(calibration_macro.namespace.eq('shared').all() and calibration_macro.method.eq('H_score_v1').any()
      and not calibration_macro.method.eq('H').any(), 'Calibration uses the same active H revision; legacy H excluded')
calibration_provenance = {'revision':H_REVISION, 'revision_hash':H_HASH,
    'manifest_sha256':hashlib.sha256(calibration_manifest_path.read_bytes()).hexdigest(),
    'source_sha256':calibration_sources,
    'scope':'Same model revision; Cuomo real counts and calibration simulated counts are distinct datasets.'}
for view,df in frames.items():
    h=df[df.method.eq('H_score_v1')]
    check(len(h)==2707 and h.revision_hash.dropna().eq(H_HASH).all(),f'{view}: H score revision identity verified')
    check(h.loc[h.present,'revision_hash'].notna().all(),f'{view}: all present H outcomes have revision hash')
    check(h.loc[h.present,'method_version'].eq(H_REVISION).all(),f'{view}: H model version matches calibration')

# Independently reconstruct plotted quantities from gene-level p-values.
groups={}
for view,df in frames.items():
    check(not df.duplicated(['method','gene_id']).any(), f'{view}: unique gene/method keys')
    groups[view]={}
    for method in order:
        d=df[df.method.eq(method)].set_index('gene_id').sort_index()
        check(len(d)==2707, f'{view}/{method}: all 2707 frozen genes retained')
        q=bh(np.where(d.usable_p,d.pvalue,1.))
        check(np.allclose(q,d.q_bh,atol=1e-12),f'{view}/{method}: BH recomputed from p-values')
        check(np.array_equal((q<=.05)&d.usable_p,d.candidate),f'{view}/{method}: candidate flags verified')
        s=summary.query('benchmark == "pseudotime" and view == @view and method == @method').iloc[0]
        check(int(d.candidate.sum())==s.candidate_count,f'{view}/{method}: candidate summary agrees')
        check(int(d.usable_p.sum())==s.usable,f'{view}/{method}: usable-p summary agrees')
        groups[view][method]=d

cc=conc.query("benchmark == 'pseudotime' and view == 'full'")
matrix=cc.pivot(index='method',columns='comparator',values='jaccard').loc[order,order]
for a in order:
    ca=groups['full'][a].candidate
    for b in order:
        cb=groups['full'][b].candidate
        check(np.isclose((ca&cb).sum()/(ca|cb).sum(),matrix.loc[a,b]),f'Jaccard verified: {a}/{b}')

thin=rel.query("benchmark == 'pseudotime' and comparison == 'full_to_downsample'")
rep=rel.query("benchmark == 'pseudotime' and denominator_policy == 'all_training_candidates'").set_index('method').loc[order]
for m in order:
    f=groups['full'][m]
    for v in ['reads_half','reads_quarter']:
        s=thin.query('method == @m and view == @v').iloc[0]
        hits=int((f.candidate&groups[v][m].candidate).sum())
        check(hits==s.numerator and int(f.candidate.sum())==s.denominator,f'{m}/{v}: retention numerator and denominator verified')
    t=groups['training'][m]; h=groups['heldout'][m]
    selected=t.candidate&h.eligible&h.present&h.usable_p
    hits=int((bh(h.loc[selected,'pvalue'])<=.05).sum())
    s=rep.loc[m]
    check(hits==s.numerator and selected.sum()==s.n_tested and t.candidate.sum()==s.denominator,
          f'{m}: replication independently recomputed (selected-set BH)')

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42,'savefig.dpi':300})
BLUE='#2166ac'; ORANGE='#b96816'; GREEN='#167869'; GREY='#dce1e5'
colors=[BLUE if m in order[:12] else '#555d66' for m in order]
y=np.arange(len(order)); figs=[]; panel_files=[]
total=rep.denominator.to_numpy(int);tested=rep.n_tested.to_numpy(int);hits=rep.numerator.to_numpy(int)

def common(ax):
    ax.set_yticks(y,labels); ax.set_ylim(len(order)-.4,-.7)
    ax.grid(axis='x',color='#e6e6e6',lw=.6); ax.set_axisbelow(True)
    ax.axhline(11.5,color='#999999',lw=.7)

def save(fig, stem, collection=True):
    fig.savefig(ROOT/f'{stem}.png',facecolor='white',bbox_inches='tight',pad_inches=.16)
    fig.savefig(ROOT/f'{stem}.pdf',facecolor='white',bbox_inches='tight',pad_inches=.16)
    if collection:
        figs.append(fig)
    else:
        panel_files.append(stem)
        plt.close(fig)

def draw_candidates(ax, title='Candidate genes'):
    ax.barh(y,full.candidate_count,color=colors,height=.68)
    for i,n in enumerate(full.candidate_count):
        ax.text(n+7,i,str(n),va='center',fontsize=10)
    common(ax)
    ax.set_xlim(0,510)
    ax.set_xlabel('Candidate genes (BH q ≤ 0.05)')
    ax.set_title(title,loc='left',fontsize=13,pad=14)

def draw_overlap(fig, ax, title='Candidate-set overlap (Jaccard)'):
    cmap=LinearSegmentedColormap.from_list('overlap_blue_green_red', ['#2166ac', '#66bd63', '#d73027'], N=257)
    im=ax.imshow(matrix.to_numpy(),vmin=0,vmax=1,cmap=cmap,aspect='equal',interpolation='none')
    ax.set_anchor('NW')
    ax.set_xticks(y,labels,rotation=60,ha='right',fontsize=9)
    ax.set_yticks(y,labels,fontsize=9)
    ax.set_title(title,loc='left',fontsize=13,pad=14)
    cb=fig.colorbar(im,ax=ax,fraction=.045,pad=.03)
    cb.set_label('Shared / union of candidates')
    cb.set_ticks([0,.25,.5,.75,1])
    ax.axhline(11.5,color='white',lw=1)
    ax.axvline(11.5,color='white',lw=1)

def draw_depth(ax, availability=False, legend=False, title=None):
    for v,c,marker,label in [('reads_half',BLUE,'o','50% reads'),('reads_quarter',ORANGE,'s','25% reads')]:
        d=thin[thin.view.eq(v)].set_index('method').loc[order]
        values=[groups[v][m].usable_p.mean() for m in order] if availability else d.estimate
        ax.scatter(values,y,c=c,marker=marker,s=45,label=label,zorder=3)
    common(ax)
    ax.set_xlim(-.02,1.02)
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xticks([0,.25,.5,.75,1])
    ax.set_xlabel('Usable p-values / 2,707 screened genes' if availability else 'Shared candidates / full-data candidates')
    ax.set_title(title or ('Genes with a usable p-value' if availability else 'Retained full-data candidates'),
                 loc='left',fontsize=13,pad=45 if legend else 14)
    if legend:
        ax.legend(loc='lower center',bbox_to_anchor=(.5,1.012),ncol=2,frameon=False,fontsize=10)

def draw_replication(ax, title='Training candidate outcomes'):
    ax.barh(y,hits,color=GREEN,label='Replicated')
    ax.barh(y,tested-hits,left=hits,color=ORANGE,label='Tested, not replicated')
    ax.barh(y,total-tested,left=tested,color=GREY,label='Not evaluable')
    common(ax)
    ax.set_xlim(0,160)
    ax.set_xlabel('Training candidate genes')
    ax.set_title(title,loc='left',fontsize=13,pad=45)
    ax.legend(loc='lower left',bbox_to_anchor=(0,1.015),ncol=3,frameon=False,
              fontsize=9,columnspacing=.7,handlelength=1.2)

def draw_replication_table(ax, method_labels=False, title='Donor replication counts and fractions'):
    ax.set_xlim(0,1.04)
    ax.set_ylim(len(order)-.4,-.7)
    ax.axis('off')
    ax.set_title(title,loc='left',fontsize=13,pad=35)
    xs=[.0,.43,.55,.65,.80,.96] if method_labels else [.08,.28,.47,.69,.9]
    headers=['Method','Train','Tested','Rep.','Rep./tested','Rep./train'] if method_labels else ['Train','Tested','Rep.','Rep./tested','Rep./train']
    for j,(x,header) in enumerate(zip(xs,headers)):
        ax.text(x,-1,header,ha='left' if method_labels and j==0 else 'center',fontsize=10,fontweight='bold')
    for i,(n,t,h) in enumerate(zip(total,tested,hits)):
        vals=[str(n),str(t),str(h),f'{h}/{t}',f'{h}/{n}']
        if method_labels:
            vals.insert(0,labels[i])
        for j,(x,val) in enumerate(zip(xs,vals)):
            ax.text(x,i,val,ha='left' if method_labels and j==0 else 'center',va='center',fontsize=11)
        if i%2==0:
            ax.axhspan(i-.45,i+.45,color='#f1f3f5',zorder=-1)

# Figure 1: matched universe and exact candidate overlap, no winner ranking.
fig,(a,b)=plt.subplots(1,2,figsize=(17,10),gridspec_kw={'width_ratios':[1,1.6]})
fig.subplots_adjust(left=.14,right=.96,top=.87,bottom=.17,wspace=.5)
fig.suptitle('Cuomo | Candidate yield and agreement depend on the method',x=.025,ha='left',y=.97,fontsize=19,fontweight='bold')
draw_candidates(a,'A  Candidate genes')
draw_overlap(fig,b,'B  Candidate-set overlap (Jaccard)')
save(fig,'01_candidate_yield_and_overlap')

# Figure 2: preserve full candidate denominator, display remaining evaluability.
fig,(a,b)=plt.subplots(1,2,figsize=(14,10),sharey=True)
fig.subplots_adjust(left=.19,right=.96,top=.81,bottom=.1,wspace=.18)
fig.suptitle('Cuomo | Less sequencing changes which candidates survive',x=.025,ha='left',y=.97,fontsize=19,fontweight='bold')
draw_depth(a,title='A  Retained full-data candidates')
draw_depth(b,availability=True,title='B  Genes with a usable p-value')
fig.legend(*a.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.57,.91),ncol=2,frameon=False,fontsize=10)
save(fig,'02_read_depth_robustness')

# Figure 3: counts separate untestable genes from tested non-replicating genes.
fig,(a,b)=plt.subplots(1,2,figsize=(15,10),gridspec_kw={'width_ratios':[1.25,1]})
fig.subplots_adjust(left=.18,right=.97,top=.83,bottom=.1,wspace=.18)
fig.suptitle('Cuomo | Donor replication is limited mainly by evaluability',x=.025,ha='left',y=.97,fontsize=19,fontweight='bold')
draw_replication(a,'A  Training candidate outcomes')
draw_replication_table(b,title='B  Donor replication counts and fractions')
save(fig,'03_donor_replication')

# Each panel is also a self-contained image, including its labels and legend.
fig,ax=plt.subplots(figsize=(8,8.5))
fig.subplots_adjust(left=.31,right=.97,top=.92,bottom=.1)
draw_candidates(ax,'Cuomo | Candidate genes')
save(fig,'01A_candidate_counts',collection=False)

fig,ax=plt.subplots(figsize=(10,9.3))
fig.subplots_adjust(left=.22,right=.90,top=.94,bottom=.22)
draw_overlap(fig,ax,'Cuomo | Candidate-set overlap (Jaccard)')
save(fig,'01B_candidate_overlap',collection=False)

for availability,stem,title in [
    (False,'02A_candidate_retention','Cuomo | Retained full-data candidates'),
    (True,'02B_pvalue_availability','Cuomo | Genes with a usable p-value')]:
    fig,ax=plt.subplots(figsize=(8.5,8.5))
    fig.subplots_adjust(left=.31,right=.97,top=.84,bottom=.1)
    draw_depth(ax,availability=availability,legend=True,title=title)
    save(fig,stem,collection=False)

fig,ax=plt.subplots(figsize=(9,8.5))
fig.subplots_adjust(left=.28,right=.97,top=.83,bottom=.1)
draw_replication(ax,'Cuomo | Training candidate outcomes')
save(fig,'03A_donor_replication',collection=False)

fig,ax=plt.subplots(figsize=(12.5,8.5))
fig.subplots_adjust(left=.03,right=.98,top=.88,bottom=.05)
draw_replication_table(ax,method_labels=True,title='Cuomo | Donor replication counts and fractions')
save(fig,'03B_replication_table',collection=False)

with PdfPages(ROOT/'Cuomo_three_figures.pdf') as pdf:
    for fig in figs:pdf.savefig(fig,facecolor='white')
for fig in figs:plt.close(fig)

full.reset_index().to_csv(ROOT/'plotted_candidate_counts.csv',index=False)
thin.to_csv(ROOT/'plotted_thinning.csv',index=False)
rep.reset_index().to_csv(ROOT/'plotted_replication.csv',index=False)
matrix.to_csv(ROOT/'plotted_jaccard.csv')
audit={'checks_passed':len(checks),'checks':checks,'benchmark':'pseudotime','H_revision_hash':H_HASH,'legacy_H_used':False,
       'calibration_H_consistency':calibration_provenance,
       'presentation':{'H_label':'H','airpart_label':'airpart','F_asterisk':False,'subtitles':False,
                       'footers':False,'BY_markers':False,'standalone_panels':panel_files,
                       'candidate_axis':'Candidate genes (BH q ≤ 0.05)',
                       'heatmap_colors':{'0':'#2166ac','0.5':'#66bd63','1':'#d73027'}},
       'report_generated_utc':json.loads((SRC/'manifest.json').read_text())['generated_utc'],
       'source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(SRC.iterdir()) if p.is_file()}}
(ROOT/'validation.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps({'checks_passed':len(checks),'candidate_range':[int(full.candidate_count.min()),int(full.candidate_count.max())],
                  'figures':3,'standalone_panels':len(panel_files),'output':str(ROOT)}))
