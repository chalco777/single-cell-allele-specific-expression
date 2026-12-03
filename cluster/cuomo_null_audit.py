"""Reaggregate saved calibration and refresh comparison plots; never refit models."""
from pathlib import Path
import sys,os,json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'.envs/v3-report-libs'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig-cluster'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=ROOT/'benchmarks/results/v3_publication'
O=ROOT/'benchmarks/results/cuomo_null_audit_20261105'
P=ROOT/'benchmarks/results/cuomo_comparison_20261105'
H='H_score_v1';REV='H-dynamic-dispersion-cluster-score-v1'
HASH='864e5fa947a721a34b3431f4ddd13288ba107fad1e6d1ddb39d1e117ef9fb377'
GEN=['DAESC_BB','DAESC_Mix','scDALI','airpart','A','B','C','D','E','F','H','I','J','M','N','O','variance_only','capture_confounded']
METHODS=pd.read_csv(S/'metadata/methods.csv').method.tolist()
assert len(METHODS)==19 and H in METHODS and 'H' not in METHODS
SOURCE={}
def read(p,cols=None):
    SOURCE[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
    return pd.read_parquet(p,columns=cols)
def save(name,d):pd.DataFrame(d).to_csv(O/(name+'.csv'),index=False)
def law(g):return {'H':'dynamic_precision','variance_only':'dynamic_precision','I':'capture_endpoints',
    'capture_confounded':'state_capture_endpoints','F':'static_donor_abnormality'}.get(g,'basic_BB')
assert len({law(g) for g in GEN})==5 and sum(law(g)=='basic_BB' for g in GEN)==13
rng=np.random.default_rng(20261105)
W=rng.multinomial(200,np.full(200,1/200),size=5000)
def interval(v):
    v=np.asarray(v,float);assert v.shape==(200,) and np.isfinite(v).all()
    b=W@v/200
    return float(v.mean()),float(np.quantile(b,.025)),float(np.quantile(b,.975)),float(v.std(ddof=1)/np.sqrt(200))
def hcheck(d):
    z=d[d.method.eq(H)]
    assert len(z)>0 and z.revision_hash.dropna().eq(HASH).all() and z.revision_hash.notna().all(),'H identity mismatch'
def summarize_null(d,namespace):
    pooled=d.groupby(['method','coverage','null_mechanism','family'],as_index=False)[['rejected','valid','attempted','present']].sum()
    rec=[];blocks=[]
    for (m,c,l),z in pooled.groupby(['method','coverage','null_mechanism'],sort=False):
        z=z.set_index('family').reindex(range(200));assert z.attempted.notna().all()
        k=z.rejected.to_numpy(float);n=z.attempted.to_numpy(float);v=z.valid.to_numpy(float)
        for metric,values in [('type_i_recorded',k/n),('invalid_fraction',(n-v)/n),('type_i_pessimistic',(k+n-v)/n)]:
            est,lo,hi,se=interval(values)
            rec.append(dict(namespace=namespace,method=m,coverage=c,null_mechanism=l,metric=metric,estimate=est,ci_low=lo,ci_high=hi,mc_se=se,
                independent_blocks=200,attempted_nulls=int(n.sum()),valid_nulls=int(v.sum()),recorded_rejections=int(k.sum()),
                missing_nulls=int((n-z.present).sum()),invalid_policy='reported separately; no all-scenarios gate'))
        # Ratio of totals with the same resampled family blocks.
        den=W@v;bb=np.divide(W@k,den,out=np.full(len(W),np.nan),where=den>0)
        rec.append(dict(namespace=namespace,method=m,coverage=c,null_mechanism=l,metric='type_i_valid_only',estimate=float(k.sum()/v.sum()),
            ci_low=float(np.nanquantile(bb,.025)),ci_high=float(np.nanquantile(bb,.975)),mc_se=float(np.nanstd(bb,ddof=1)),
            independent_blocks=200,attempted_nulls=int(n.sum()),valid_nulls=int(v.sum()),recorded_rejections=int(k.sum()),missing_nulls=int((n-z.present).sum())))
        for f,value in enumerate(k/n):blocks.append(dict(namespace=namespace,method=m,coverage=c,null_mechanism=l,family=f,rate=value))
    save('null_mechanisms_'+namespace,rec)
    b=pd.DataFrame(blocks);macro=[]
    for subset,mask in [('basic',b.null_mechanism.eq('basic_BB')),('stress',b.null_mechanism.ne('basic_BB')),('balanced_all',np.ones(len(b),bool))]:
        for m,z in b[mask].groupby('method',sort=False):
            vv=z.groupby('family').rate.mean().reindex(range(200)).to_numpy();est,lo,hi,se=interval(vv)
            macro.append(dict(namespace=namespace,subset=subset,method=m,estimate=est,ci_low=lo,ci_high=hi,mc_se=se,independent_blocks=200,
                weighting='equal null mechanisms and coverage; repetitions within same law pooled'))
    save('null_macro_'+namespace,macro)
    return pd.DataFrame(rec),pd.DataFrame(macro)

def load_nulls():
    nulls=[];fdr=[];fresh=[]
    cols=['method','gene_id','family','truth_effect','pvalue','usable_p','present','revision_hash']
    for c in [3,10,30]:
      for gi,g in enumerate(GEN):
        stem=f'coverage_{c}_{g}'
        d=read(S/f'simulation/rows/{stem}.parquet',cols);hcheck(d)
        assert not d.duplicated(['method','gene_id']).any()
        assert d.groupby(['method','family']).size().eq(13).all()
        z=d[d.truth_effect.eq(0)].copy();z['rejected']=z.usable_p&z.pvalue.lt(.05);z['valid']=z.usable_p.astype(int)
        z['attempted']=1
        a=z.groupby(['method','family'],as_index=False)[['rejected','valid','attempted','present']].sum();a['coverage']=c;a['generator']=g;a['null_mechanism']=law(g);nulls.append(a)
        f=read(S/f'simulation/families/{stem}.parquet');f=f[f.alpha.eq(.05)]
        for m,v in f.groupby('method',sort=False):
            vv=v.set_index('family').reindex(range(200));assert len(v)==200
            est,lo,hi,se=interval(vv.fdp)
            fdr.append(dict(method=m,coverage=c,generator=g,estimate=est,ci_low=lo,ci_high=hi,mc_se=se,independent_families=200,
                nulls_per_family=int(v.n_null.iloc[0]),alternatives_per_family=int(v.n_alternative.iloc[0]),
                family_BH_q=.05,invalid_as_nonrejection=True))
        index=[(cc,gg) for cc in [3,10,30] for gg in GEN].index((c,g))
        ff=read(S/f'H_score/simulation/rows/stratum_{index:03d}.parquet',cols);hcheck(ff)
        zz=ff[ff.truth_effect.eq(0)].copy();zz['rejected']=zz.usable_p&zz.pvalue.lt(.05);zz['valid']=zz.usable_p.astype(int);zz['attempted']=1
        aa=zz.groupby(['method','family'],as_index=False)[['rejected','valid','attempted','present']].sum();aa['coverage']=c;aa['generator']=g;aa['null_mechanism']=law(g);fresh.append(aa)
        print('AUDIT',stem,flush=True)
    d=pd.concat(nulls,ignore_index=True);save('null_family_counts',d);save('fdr_by_full_scenario',fdr)
    save('null_recipe_map',[dict(generator=g,null_mechanism=law(g),nulls_per_family=13 if g in ['variance_only','capture_confounded'] else 10,
        alternatives_per_family=0 if g in ['variance_only','capture_confounded'] else 3) for g in GEN])
    return summarize_null(d,'shared'),summarize_null(pd.concat(fresh,ignore_index=True),'H_fresh')

def power():
    f=read(S/'power/family_power.parquet');f=f[f.effect_size.astype(str).eq('all')]
    paired=[];points=[];ii,jj=np.triu_indices(19,1)
    for metric in ['family_bh','size_adjusted_crossfit']:
        z=f[f.metric.eq(metric)];keys=['coverage','generator','family']
        x=z.pivot(index=keys,columns='method',values='family_power').reindex(columns=METHODS)
        complete=z.pivot(index=keys,columns='method',values='complete_family').reindex(columns=METHODS).fillna(False).all(axis=1)&x.notna().all(axis=1)
        assert complete.all(),'Missing families require explicit handling, not silent pooling'
        meta=x.index.to_frame(index=False)
        masks={'all':np.ones(len(x),bool),'original_generators':meta.generator.isin(GEN[:4]).to_numpy()}
        masks.update({f'coverage_{c}':meta.coverage.eq(c).to_numpy() for c in [3,10,30]})
        for subset,mask in masks.items():
            xx=x.loc[mask].groupby(level='family').mean().reindex(range(200))
            assert xx.notna().all().all()
            obs=xx.to_numpy().mean(axis=0);boot=W@xx.to_numpy()/200
            delta=boot[:,ii]-boot[:,jj];point=obs[ii]-obs[jj];se=delta.std(axis=0,ddof=1)
            standardized=np.divide(abs(delta-point),se,out=np.zeros_like(delta),where=se>1e-14)
            crit=np.quantile(standardized.max(axis=1),.95)
            for j,m in enumerate(METHODS):points.append(dict(metric=metric,subset=subset,method=m,power=obs[j],ci_low=np.quantile(boot[:,j],.025),ci_high=np.quantile(boot[:,j],.975),
                independent_joint_blocks=200,saved_scenario_families=int(mask.sum()),ci_method='common family-index block bootstrap across all scenarios'))
            for k,(a,b) in enumerate(zip(ii,jj)):paired.append(dict(metric=metric,subset=subset,method=METHODS[a],comparator=METHODS[b],difference=point[k],
                simultaneous_low=point[k]-crit*se[k],simultaneous_high=point[k]+crit*se[k],bootstrap_se=se[k],simultaneous_pairs=171,independent_joint_blocks=200))
    save('power_joint_blocks',points);save('paired_power_joint_blocks',paired)
    return pd.DataFrame(points),pd.DataFrame(paired)

def plots(macro,powers,pairs):
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    labels=[m.replace('daesc_','DAESC-').replace('scdali_','scDALI-') for m in METHODS]
    y=np.arange(19)
    # Regenerate reference plot from original saved rank counts, preserving exact H identity.
    cur=pd.read_csv(P/'reference_topk.csv');assert set(cur.method)==set(METHODS)
    fig,axs=plt.subplots(1,2,figsize=(15,8));fig.subplots_adjust(bottom=.21,top=.86,right=.82,wspace=.25)
    for j,ref in enumerate(['supp8','supp3']):
        ax=axs[j];d=cur[cur.reference.eq(ref)]
        for i,m in enumerate(METHODS):
            z=d[d.method.eq(m)];ax.plot(z.k,z.hit_fraction,'o-',ms=3,lw=1,color=plt.cm.tab20(i),label=labels[i])
        ax.axhline(d.positive_universe.iloc[0]/d.universe.iloc[0],color='black',ls=':',label='Reference prevalence')
        ax.set(xlabel='Same number of top-ranked genes',ylabel='Fraction with published dynamic evidence',ylim=(0,1),title='Supplement 8: pseudotime q < .10' if j==0 else 'Supplement 3: dynamic flag')
        ax.grid(alpha=.2)
    axs[1].legend(bbox_to_anchor=(1.02,1),loc='upper left',fontsize=8)
    fig.suptitle('Cuomo reference agreement | active H_score_v1',fontsize=17)
    fig.text(.04,.04,'Shared reference-tested genes and usable tests for all 19 methods; missing labels remain unknown.\nSame-cohort ASE reference: corroboration, not independent accuracy. H_score_v1 is the current H within v3.\nLegacy H is excluded. Ties and exact counts are retained in reference_topk.csv.',fontsize=10)
    figs=[(fig,'01_reference_agreement')]
    fig,axs=plt.subplots(1,3,figsize=(17,10),sharey=True);fig.subplots_adjust(left=.16,right=.98,bottom=.21,top=.85,wspace=.23)
    for j,subset in enumerate(['basic','stress']):
        d=macro[macro.subset.eq(subset)].set_index('method').loc[METHODS]
        axs[j].errorbar(d.estimate,y,xerr=[d.estimate-d.ci_low,d.ci_high-d.estimate],fmt='o',capsize=2,color='#2166ac')
        axs[j].axvline(.05,color='black',ls=':');axs[j].set(xlabel='Recorded null rejection rate',title='A  Basic null, pooled repetitions' if j==0 else 'B  Four distinct stress null laws',xlim=(0,max(.12,float(d.ci_high.max())*1.05)))
        axs[j].grid(axis='x',alpha=.2)
    for subset,color,marker in [('all','#2166ac','o'),('original_generators','#b96816','s')]:
        d=powers.query('metric == "family_bh" and subset == @subset').set_index('method').loc[METHODS]
        axs[2].scatter(d.power,y,c=color,marker=marker,label=subset.replace('_',' '))
    axs[0].set_yticks(y,labels);axs[0].invert_yaxis();axs[2].set(xlabel='Simulated family-BH power',title='C  Descriptive power',xlim=(0,1));axs[2].legend(fontsize=8)
    fig.suptitle('Calibration by actual null mechanism | no universal pass/fail gate',fontsize=17)
    fig.text(.035,.035,'A: 13 generator labels share one basic null law. B: equal weighting of four other null laws and three depths.\nIntervals resample 200 joint family-index blocks; all methods/scenarios remain paired. Nominal type-I = 5% (dotted).\nRecorded rejections / all null outcomes; invalid rates and pessimistic bounds are reported separately in audit tables.\nFDR depends on the alternatives: retain 54 full-scenario FDR estimates, not five merged FDR estimates. H = active H_score_v1.',fontsize=10)
    figs.append((fig,'02_calibration_and_power'))
    primary=powers.query('metric == "family_bh" and subset == "all"').sort_values('power',ascending=False);leader=primary.iloc[0].method
    pp=pairs.query('metric == "family_bh" and subset == "all"');rows=[]
    for m in METHODS:
        if m==leader:continue
        z=pp[((pp.method==leader)&(pp.comparator==m))|((pp.method==m)&(pp.comparator==leader))].iloc[0];sgn=1 if z.method==leader else -1
        lo=z.simultaneous_low if sgn==1 else -z.simultaneous_high;hi=z.simultaneous_high if sgn==1 else -z.simultaneous_low
        rows.append(dict(comparator=m,difference=sgn*z.difference,low=lo,high=hi))
    d=pd.DataFrame(rows);save('leader_joint_block_intervals',d)
    fig,ax=plt.subplots(figsize=(11,9));fig.subplots_adjust(left=.24,bottom=.21,top=.85)
    ax.errorbar(d.difference,np.arange(18),xerr=[d.difference-d.low,d.high-d.difference],fmt='o',capsize=3)
    ax.set(yticks=np.arange(18),yticklabels=d.comparator,xlabel=f'Family-BH simulated power: {leader} minus comparator');ax.invert_yaxis();ax.axvline(0,color='black',ls=':');ax.axvline(.05,color='#888',ls='--')
    fig.suptitle(f'Descriptive power leader: {leader} | paired joint-block uncertainty',fontsize=15)
    fig.text(.035,.04,'95% simultaneous bootstrap intervals across all 171 pairs, including selection of the descriptive leader.\nResample the same 200 family indices jointly across generators, coverages and methods; 5,000 draws.\nDashed: 5 percentage points (historical effect-size reference, not a universal eligibility gate).\nPower is interpreted alongside error rates in the same regimes; it does not certify real-data accuracy. H = H_score_v1.',fontsize=10)
    figs.append((fig,'03_paired_power_differences'))
    for fig,stem in figs:
        for ext in ['png','pdf']:
            fig.savefig(O/f'{stem}.{ext}',dpi=250)
            fig.savefig(P/f'{stem}.{ext}',dpi=250)
        plt.close(fig)
    return leader

O.mkdir(parents=True,exist_ok=True)
assert not (O/'manifest.json').exists(),'Refusing to replace completed audit'
reg=json.loads((ROOT/'logs/v3/h_score_revision.json').read_text());assert reg['revision']==REV and reg['revision_hash']==HASH
(shared,fresh)=load_nulls();powers,pairs=power();leader=plots(shared[1],powers,pairs)
hcal=read(S/'H_score/calibration/scenario_metrics.parquet')
save('H_fresh_fdr_by_full_scenario',hcal[hcal.metric.eq('fdr')&hcal.alpha.eq(.05)])
fresh_complete=pd.read_csv(O/'null_mechanisms_H_fresh.csv');assert len(fresh_complete)==5*3*4
save('H_fresh_vs_shared',pd.concat([shared[0][shared[0].method.eq(H)],fresh[0]],ignore_index=True))
text=f'''# Auditoría de calibración y actualización de figuras

La crítica reduce la diversidad de nulos que se había descrito, pero no invalida las realizaciones guardadas. Hay5 mecanismos nulos y3 coberturas. Los13 nombres con nulo básico aumentan precisión, no diversidad. H y variance_only comparten ley nula; I y capture_confounded son diferentes.

Error tipo I y FDR no son equivalentes: FDR depende también de los alternativos y conserva54 escenarios completos. Solo16 generadores tienen alternativas; los otros2 son estrés totalmente nulo. Las familias se repiten como bloques de metadatos/entrenamiento entre escenarios: los intervalos nuevos remuestrean conjuntamente200 índices de familia, no9600 familias supuestamente independientes. Los puntos de potencia no cambian por esa corrección; su incertidumbre sí puede cambiar.

Para un proyecto de rotación, lo existente basta para una comparación interna acotada con tasas de error, incertidumbre, fallos numéricos y estrés explícitos. No hace falta repetirlo todo. No prueba robustez universal, nuevos tamaños de donantes ni dependencia celular arbitraria. No se añadieron datos simulados ni ajustes. Las permutaciones requieren invariancia de la prueba completa bajo la nula; efecto cero por sí solo no garantiza exactitud.

H verificada: {REV}, hash{HASH}. Los datos pareados son seed20261102; la validación de conteos nuevos es seed20261104 estratos0–53. La antigua marca incomplete de132 estratos no determina la completitud de estos54. La H legacy está excluida. La validación fresca usa un pipeline previamente entrenado: no es otro estudio independiente.

Líder descriptivo de potencia BH: {leader}. Consultar leader_joint_block_intervals.csv para magnitud e intervalos corregidos; interpretar con tasas de error en el mismo régimen. No se aplica54/54 como veto. La potencia ajustada por tamaño es una sensibilidad con umbral p bruto, no potencia BH ni reparación de un método.

Tablas: null_recipe_map, null_mechanisms_shared, null_macro_shared, fdr_by_full_scenario, H_fresh_vs_shared, power_joint_blocks y paired_power_joint_blocks. Las3 figuras de comparación se regeneraron en el directorio de comparación original. Las3 figuras reales se regeneran con el script original más comprobación explícita de revisión H.

Simulaciones significativas aquí quiere decir que sus mecanismos, cantidades, incertidumbre y límites permiten inferencias acotadas; no significa forzar diferencias estadísticamente significativas entre métodos.
'''
(O/'REPORT_ES.md').write_text(text)
manifest=dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),job=os.getenv('SLURM_JOB_ID'),
    H_revision=REV,H_revision_hash=HASH,legacy_H_used=False,null_mechanisms=5,generator_labels=18,alternative_generators=16,
    independent_joint_blocks=200,bootstrap_draws=5000,new_fits=0,new_simulations=0,source_sha256=SOURCE)
(O/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
with (ROOT/'PROGRESS.md').open('a') as f:f.write(f'\n## [{manifest["completed_utc"]}] Null-mechanism audit completed\n- Job{manifest["job"]}:5 laws x3 depths, FDR54 scenarios,200 joint family blocks; no refitting/resimulation.\n- H: {REV}; exact revision checked, legacy excluded.\n- Regenerated3 comparison figures; outputs benchmarks/results/cuomo_null_audit_20261105/.\n- Interpretation: reuse sufficient for scoped rotation comparison; no universal54/54 gate or universal robustness claim. Next: regenerate/review all6 figures and sync artifacts.\n')
print('COMPLETE',json.dumps({k:v for k,v in manifest.items() if k!='source_sha256'}),flush=True)
