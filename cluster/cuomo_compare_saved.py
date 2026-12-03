"""Post-hoc reference agreement and simultaneous paired power analysis. No fitting."""
import argparse, hashlib, json, os, sys, datetime, itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'.envs/v3-report-libs'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.mplconfig-cluster'))
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

URL='https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-14457-z/MediaObjects/'
S=ROOT/'benchmarks/results/v3_publication'
R=ROOT/'literature/source/cuomo_reference_20261105'
O=ROOT/'benchmarks/results/cuomo_comparison_20261105'
SOURCES={}
def read(path,**kwargs):
    SOURCES[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_parquet(path) if path.suffix=='.parquet' else pd.read_csv(path,**kwargs)
def save(name,data):
    pd.DataFrame(data).to_csv(O/(name+'.csv'),index=False)
def ids(s):return s.astype(str).str.strip().str.split('.').str[0]
def flags(s):
    if s.dtype==bool:return s
    t=s.astype(str).str.lower(); assert t.isin(['true','false']).all()
    return t.eq('true')
def bh(p):
    p=np.asarray(p,float);n=len(p);ix=np.argsort(p);out=np.empty(n)
    out[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*n/np.arange(1,n+1))[::-1])[::-1]);return out
def reference_table(d,kind):
    d=d.copy();d['gene_id']=ids(d.ensembl_gene_id)
    if kind=='supp8':
        assert d.factor.eq('pseudotime').all()
        assert d.qval.between(0,1).all()
        d['positive']=d.qval.lt(.1)
        g=d.groupby('gene_id').agg(positive=('positive','any'),min_published_q=('qval','min'),n_pairs=('snp_id','nunique'))
    else:
        d['positive']=flags(d.dynamic_qtl)
        g=d.groupby('gene_id').agg(positive=('positive','any'),n_pairs=('snp_id','nunique'))
    return g.reset_index()
def tie_bounds(d,k):
    z=d.sort_values(['pvalue','gene_id']); cutoff=z.iloc[k-1].pvalue
    fixed=z[z.pvalue.lt(cutoff)];tie=z[z.pvalue.eq(cutoff)];slots=k-len(fixed)
    hit=int(fixed.positive.sum());pos=int(tie.positive.sum());neg=len(tie)-pos
    return hit+max(0,slots-neg),hit+min(slots,pos),len(tie),cutoff
def self_test():
    assert np.allclose(bh([.01,.04,.2]),[.03,.06,.2])
    d=pd.DataFrame({'gene_id':['a','b','c'],'pvalue':[.01,.02,.02],'positive':[True,False,True]})
    assert tie_bounds(d,2)[:2]==(1,2)
    d=pd.DataFrame({'ensembl_gene_id':['g.1','g.1','h.2'],'snp_id':['a','b','c'],
                    'factor':['pseudotime']*3,'qval':[.2,.01,.9]})
    z=reference_table(d,'supp8').set_index('gene_id');assert z.loc['g','positive'] and not z.loc['h','positive']
    print('SELF TEST: BH, rank ties, version stripping and pair-to-gene union passed',flush=True)

def run_reference(real,methods):
    audits=[]; curves=[]; overlaps=[]; gene_tables=[]
    for kind,file in [('supp8','supplementary_data_8.txt'),('supp3','supplementary_data_3.txt')]:
        raw=read(R/file,sep='\t');ref=reference_table(raw,kind)
        data=real.merge(ref,on='gene_id',how='left',validate='many_to_one')
        # All methods must have a usable test; reference-unlisted genes remain unknown.
        valid=data.groupby('gene_id').usable_p.agg(['sum','count'])
        common=set(valid.index[(valid['sum']==len(methods))&(valid['count']==len(methods))])&set(ref.gene_id)
        label=ref.set_index('gene_id').positive;N=len(common);P=int(label.loc[sorted(common)].sum())
        assert N>300 and 0<P<N
        audits.append(dict(reference=kind,raw_rows=len(raw),tested_genes=len(ref),positive_genes=int(ref.positive.sum()),
                           matched_frozen_genes=int(ref.gene_id.isin(real.gene_id).sum()),common_valid_genes=N,common_positive_genes=P,
                           aggregation='any published positive SNP-gene pair; unlisted genes unknown',positive_definition='qval < .10, factor pseudotime' if kind=='supp8' else 'dynamic_qtl TRUE'))
        save('reference_labels_'+kind,ref)
        for m in methods:
            a=data[data.method.eq(m)].copy();assert len(a)==2707
            known=a.positive.notna(); cand=a.candidate
            b=a[a.gene_id.isin(common)].sort_values(['pvalue','gene_id']).copy()
            b['rank']=np.arange(1,len(b)+1);b['reference']=kind;gene_tables.append(b[['reference','gene_id','method','pvalue','q_bh','candidate','positive','rank']])
            for k in [25,50,100,200,300]:
                h=int(b.head(k).positive.sum());lo,hi,ties,cut=tie_bounds(b,k)
                curves.append(dict(reference=kind,method=m,k=k,hits=h,hit_fraction=h/k,reference_recall=h/P,
                    fold_enrichment=(h/k)/(P/N),universe=N,positive_universe=P,tie_min_hits=lo,tie_max_hits=hi,
                    boundary_tie_size=ties,p_cutoff=cut,hypergeom_p_descriptive=float(hypergeom.sf(h-1,N,P,k))))
            overlaps.append(dict(reference=kind,method=m,full_candidates=int(cand.sum()),known_candidates=int((cand&known).sum()),
                reference_positive_candidates=int((cand&a.positive.fillna(False)).sum()),unknown_candidates=int((cand&~known).sum()),
                reference_positive_usable=int((a.usable_p&a.positive.fillna(False)).sum()),usable=int(a.usable_p.sum()),
                reference_tested_usable=int((a.usable_p&known).sum()),native_warning_rows=int(a.native_warning_or_nonconvergence.sum())))
    c=pd.DataFrame(curves)
    # Correct all reported reference enrichment tests together; still not truth-validation p-values.
    c['enrichment_bh_all_reported_tests']=bh(c.hypergeom_p_descriptive)
    save('reference_coverage',audits);save('reference_topk',c);save('reference_candidate_overlap',overlaps)
    save('reference_gene_rankings',pd.concat(gene_tables,ignore_index=True))
    return c,pd.DataFrame(audits)

def simulation(methods,draws):
    fam=read(S/'power/family_power.parquet');fam=fam[fam.effect_size.astype(str).eq('all')]
    cal=read(S/'calibration/scenario_metrics.parquet');g=cal[cal.metric.eq('joint_gate_scenario')].copy()
    gate=[]
    official=json.loads((ROOT/'simulations/results/v3_calibration/confirmation/gate.json').read_text())
    SOURCES['simulations/results/v3_calibration/confirmation/gate.json']=hashlib.sha256((ROOT/'simulations/results/v3_calibration/confirmation/gate.json').read_bytes()).hexdigest()
    hpath=ROOT/'simulations/results/v3_H_score/confirmation/gate.json'
    hgate=json.loads(hpath.read_text()) if hpath.exists() else {'status':'missing'}
    if hpath.exists():SOURCES[str(hpath.relative_to(ROOT))]=hashlib.sha256(hpath.read_bytes()).hexdigest()
    for m in methods:
        z=g[g.method.eq(m)]; passed=int(z.estimate.sum());complete=len(z)==54 and z.complete.all() and z.n_families.ge(200).all()
        status=hgate.get('status','missing') if m=='H_score_v1' else official.get('models',{}).get(m,'not_applicable_existing')
        eligible=bool(complete and passed==54 and (status=='pass' or status=='not_applicable_existing'))
        gate.append(dict(method=m,passing_scenarios=passed,expected_scenarios=54,complete=bool(complete),
                         official_gate=status,eligible_for_superiority_claim=eligible,max_type_i_upper=float(z.type_i_upper.max()),max_fdr_upper=float(z.fdr_upper.max())))
    save('calibration_decision',gate);save('calibration_scenarios',g)
    pairs=[];powers=[];completion=[]
    ii,jj=np.triu_indices(len(methods),1)
    for metric in ['family_bh','size_adjusted_crossfit']:
        f=fam[fam.metric.eq(metric)]
        keys=['coverage','generator','family']
        assert not f.duplicated(keys+['method']).any()
        x=f.pivot(index=keys,columns='method',values='family_power').reindex(columns=methods)
        good=f.pivot(index=keys,columns='method',values='complete_family').reindex(columns=methods).fillna(False).all(axis=1)&x.notna().all(axis=1)
        completion.append(dict(metric=metric,expected_families=9600,available_families=len(x),joint_complete_families=int(good.sum())))
        x=x.loc[good];meta=x.index.to_frame(index=False)
        subsets={'all':np.ones(len(x),bool),'original_generators':meta.generator.isin(['DAESC_BB','DAESC_Mix','scDALI','airpart']).to_numpy()}
        subsets.update({f'coverage_{c}':meta.coverage.eq(c).to_numpy() for c in [3,10,30]})
        for subset,keep in subsets.items():
            xx=x.to_numpy(float)[keep];mm=meta.loc[keep].reset_index(drop=True);assert len(xx)>0
            assert np.isfinite(xx).all() and ((xx>=0)&(xx<=1)).all()
            groups=mm.groupby(['coverage','generator'],sort=True).indices
            # Identical family counts per scenario are required for balanced weighting.
            sizes=[len(v) for v in groups.values()];assert len(set(sizes))==1
            obs=xx.mean(axis=0);boot=np.zeros((draws,len(methods)));rng=np.random.default_rng(20261105)
            for v in groups.values():
                w=rng.multinomial(len(v),np.full(len(v),1/len(v)),size=draws)
                boot+=w@xx[np.asarray(v)]
            boot/=len(xx);delta=boot[:,ii]-boot[:,jj];point=obs[ii]-obs[jj]
            se=delta.std(axis=0,ddof=1);center=delta-point
            # Fixed bootstrap standardization; all 171 pairs corrected within metric/subset.
            z=np.divide(np.abs(center),se,out=np.zeros_like(center),where=se>1e-14)
            critical=float(np.quantile(z.max(axis=1),.95));lower=point-critical*se;upper=point+critical*se
            for q,(a,b) in enumerate(zip(ii,jj)):
                pairs.append(dict(metric=metric,subset=subset,method=methods[a],comparator=methods[b],difference=point[q],
                     simultaneous_low=lower[q],simultaneous_high=upper[q],bootstrap_se=se[q],critical=critical,
                     paired_families=len(xx),n_scenarios=len(groups),draws=draws,simultaneous_pairs=len(ii),
                     ci_scope='95% across 171 method pairs within metric/subset; not across metrics/subsets; post-hoc conditional simulation design'))
            for j,m in enumerate(methods):powers.append(dict(metric=metric,subset=subset,method=m,power=obs[j],paired_families=len(xx)))
            print('SIMULATION',metric,subset,'families',len(xx),flush=True)
    save('paired_power_simultaneous',pairs);save('power_balanced',powers);save('simulation_completeness',completion)
    return pd.DataFrame(gate),pd.DataFrame(powers),pd.DataFrame(pairs)

def figures(curves,gates,powers,pairs,methods):
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    names={m:m.replace('daesc_','DAESC-').replace('scdali_','scDALI-').replace('_',' ') for m in methods}
    fig,axes=plt.subplots(1,2,figsize=(15,8));fig.subplots_adjust(bottom=.2,top=.86,right=.82,wspace=.25)
    for j,ref in enumerate(['supp8','supp3']):
        ax=axes[j];c=curves[curves.reference.eq(ref)]
        for i,m in enumerate(methods):
            z=c[c.method.eq(m)];ax.plot(z.k,z.hit_fraction,marker='o',ms=3,lw=1,color=plt.cm.tab20(i),label=names[m])
        ax.set(xlabel='Number of highest-ranked genes selected (same k)',ylabel='Fraction with published dynamic evidence',ylim=(0,1),title='Pseudotime q < .10 (primary)' if j==0 else 'dynamic_qtl flag (sensitivity)');ax.grid(alpha=.2)
        ax.axhline(c.positive_universe.iloc[0]/c.universe.iloc[0],color='black',ls=':',label='Reference prevalence')
    axes[1].legend(bbox_to_anchor=(1.02,1),loc='upper left',fontsize=8)
    fig.suptitle('Cuomo reference agreement at matched list sizes',fontsize=17,fontweight='bold')
    fig.text(.05,.04,'Only reference-tested genes with usable p-values in all 19 methods. Ties use gene ID; bounds are in reference_topk.csv.\nSame-cohort ASE evidence: agreement is corroboration, not independent accuracy, FDR or power.\nReference-negative means not significant in the published analysis; it does not establish biological absence.',fontsize=10)
    for ext in ['png','pdf']:fig.savefig(O/f'01_reference_agreement.{ext}',dpi=250)
    plt.close(fig)
    fig,(a,b)=plt.subplots(1,2,figsize=(14,9));fig.subplots_adjust(left=.18,bottom=.2,top=.86,wspace=.25)
    y=np.arange(len(methods));gg=gates.set_index('method').loc[methods]
    a.barh(y,gg.passing_scenarios,color='#587b8b');a.axvline(54,color='black',ls=':');a.set(yticks=y,yticklabels=[names[m] for m in methods],xlim=(0,57),xlabel='Scenarios passing both original upper-bound criteria / 54',title='Calibration: all scenarios must pass');a.invert_yaxis()
    for i,n in enumerate(gg.passing_scenarios):a.text(n+.4,i,str(n),va='center')
    for subset,c,marker in [('all','#2166ac','o'),('original_generators','#b96816','s')]:
        z=powers.query('metric == "family_bh" and subset == @subset').set_index('method').loc[methods]
        b.scatter(z.power,y,label=subset.replace('_',' '),color=c,marker=marker)
    b.set(yticks=y,yticklabels=[],xlabel='Power at family BH q = .05 (known simulated alternatives)',title='Descriptive power on identical families',xlim=(0,1));b.invert_yaxis();b.legend()
    fig.suptitle('Calibration must precede any power-based winner claim',fontsize=17,fontweight='bold')
    fig.text(.05,.04,'Power points are descriptive; simultaneous paired difference intervals are in paired_power_simultaneous.csv.\nOriginal generators exclude all new-model generators. Family BH uses 13-feature families, not genome-wide testing.\nInvalid fits count as non-discoveries; computationally missing families excluded jointly. Official gate status is preserved.',fontsize=10)
    for ext in ['png','pdf']:fig.savefig(O/f'02_calibration_and_power.{ext}',dpi=250)
    plt.close(fig)
    primary=powers.query('metric == "family_bh" and subset == "all"').sort_values('power',ascending=False)
    leader=primary.iloc[0].method;pp=pairs.query('metric == "family_bh" and subset == "all"').copy();rows=[]
    for m in methods:
        if m==leader:continue
        z=pp[((pp.method==leader)&(pp.comparator==m))|((pp.method==m)&(pp.comparator==leader))].iloc[0]
        forward=z.method==leader
        rows.append(dict(comparator=m,difference=z.difference if forward else -z.difference,
                         low=z.simultaneous_low if forward else -z.simultaneous_high,high=z.simultaneous_high if forward else -z.simultaneous_low))
    d=pd.DataFrame(rows);save('leader_paired_intervals',d)
    fig,ax=plt.subplots(figsize=(11,9));fig.subplots_adjust(left=.23,bottom=.19,top=.85)
    ax.errorbar(d.difference,np.arange(len(d)),xerr=np.array([d.difference-d.low,d.high-d.difference]),fmt='o',color='#2166ac',capsize=3)
    ax.set(yticks=np.arange(len(d)),yticklabels=[names[m] for m in d.comparator],xlabel=f'Simulated family-BH power: {names[leader]} minus comparator');ax.invert_yaxis();ax.axvline(0,color='black',ls=':');ax.axvline(.05,color='#999',ls='--')
    fig.suptitle(f'Descriptive power leader: {names[leader]}',fontsize=17,fontweight='bold')
    fig.text(.04,.04,'95% simultaneous bootstrap intervals across all 171 pairs, conditional on this saved simulation design.\nLeader chosen from all methods; multiplicity includes that selection. Dashed line: +5 percentage points.\nThis is not a validated winner if calibration fails, nor evidence of independent real-data accuracy.',fontsize=10)
    for ext in ['png','pdf']:fig.savefig(O/f'03_paired_power_differences.{ext}',dpi=250)
    plt.close(fig)
    return leader,d

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--self-test',action='store_true');ap.add_argument('--draws',type=int,default=5000);args=ap.parse_args()
    self_test()
    if args.self_test:return
    assert args.draws==5000,'Production bootstrap fixed at 5000'
    O.mkdir(parents=True,exist_ok=True)
    if (O/'manifest.json').exists():raise RuntimeError('Completed analysis exists; refusing overwrite')
    meta=read(S/'metadata/methods.csv');methods=meta.method.tolist();assert len(methods)==19
    real=read(S/'real/rows/pseudotime_full.parquet');assert not real.duplicated(['method','gene_id']).any()
    real['gene_id']=ids(real.gene_id);assert real.provenance_compatible.all()
    assert len(real)==2707*19 and set(real.method)==set(methods)
    for m,d in real.groupby('method'):
        q=bh(np.where(d.usable_p,d.pvalue,1.));assert np.allclose(q,d.q_bh,atol=1e-12)
        assert np.array_equal((q<=.05)&d.usable_p,d.candidate)
    c,a=run_reference(real,methods);g,p,d=simulation(methods,args.draws);leader,intervals=figures(c,g,p,d,methods)
    eligible=g[g.eligible_for_superiority_claim].method.tolist()
    # Require dominance of all competitors and original >=5pp best-baseline criterion.
    existing=set(meta.loc[meta.method_class.eq('existing'),'method'])
    gain=intervals[intervals.comparator.isin(existing)].difference.min()
    winner=leader if leader in eligible and intervals.low.gt(0).all() and gain>=.05 else None
    decision=dict(validated_winner=winner,descriptive_simulation_power_leader=leader,calibration_eligible_methods=eligible,
         leader_min_gain_over_existing=float(gain),all_competitors_simultaneously_beaten=bool(intervals.low.gt(0).all()),
         conclusion='No validated winner; separate reference agreement, calibration and descriptive power.' if winner is None else 'Within-design simulation winner only; no cross-study superiority.',
         reference_is_independent=False,posthoc=True)
    (O/'decision.json').write_text(json.dumps(decision,indent=2)+'\n')
    top=c[c.reference.eq('supp8')&c.k.eq(100)].sort_values('hits',ascending=False)
    report=['# Comparación de Cuomo: resultados guardados', '', decision['conclusion'],
        '',f'Líder descriptivo de potencia BH en simulación: **{leader}**. Modelos que cumplen todos los requisitos de calibración: {eligible}.',
        '', '## Referencia publicada y cobertura', '',a.to_markdown(index=False) if False else a.to_csv(index=False),
        'Suplemento 8 es primario: factor pseudotime y qval < .10. Se agrega cualquier pareja positiva por gen; no se recalcula el q publicado.',
        'Suplemento 3 es sensibilidad: dynamic_qtl TRUE. No equivalen a los 899 efectos citados en otra sección/diseño del artículo.',
        'Ausente = desconocido. No significativo en referencia = no demostrado, no negativo biológico. Misma cohorte y ASE: corroboración no independiente.',
        '', '## Coincidencia a igual tamaño: top 100 (primario)', '',top[['method','hits','universe','positive_universe','tie_min_hits','tie_max_hits']].to_csv(index=False),
        '', '## Calibración y potencia', '',g.to_csv(index=False),
        'Los intervalos simultáneos corrigen 171 pares dentro de cada métrica/subconjunto. Los subconjuntos y la métrica ajustada son sensibilidades, no confirmaciones adicionales.',
        'No se asume que una diferencia no significativa pruebe equivalencia. Sin pasar calibración, una ventaja de potencia no certifica superioridad.',
        'Bootstrap condicionado a estos generadores; no prueba generalización a otra cohorte ni control genómico de FDR. BH se aplica en familias simuladas de 13 rasgos.',
        '', '## Figuras', '', '01_reference_agreement: recuperación de referencia a igual número seleccionado; 02_calibration_and_power: validez antes de potencia; 03_paired_power_differences: intervalos del líder descriptivo frente a todos.',
        '', '## Reproducibilidad', '',f'Job SLURM: {os.getenv("SLURM_JOB_ID","local")}; 5000 bootstrap pareados estratificados; semilla 20261105; ningún ajuste nuevo.',
        'Fuentes y hashes en manifest.json; valores completos en CSV. Advertencias nativas y desconocidos se conservan en reference_candidate_overlap.csv.']
    (O/'REPORT_ES.md').write_text('\n'.join(report)+'\n')
    for path in [Path(__file__),ROOT/'benchmarks/CUOMO_COMPARISON_20261105.md']:
        SOURCES[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
    manifest=dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),slurm_job=os.getenv('SLURM_JOB_ID'),
                  source_sha256=SOURCES,bootstrap_draws=5000,seed=20261105,model_fits=0,new_simulations=0,
                  reference_urls={f:URL+asset for f,asset in [('supplementary_data_3.txt','41467_2020_14457_MOESM5_ESM.txt'),('supplementary_data_8.txt','41467_2020_14457_MOESM10_ESM.txt')]},
                  versions={'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__},decision=decision)
    (O/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with (ROOT/'PROGRESS.md').open('a') as f:
        f.write(f'\n## [{manifest["completed_utc"]}] Saved Cuomo comparison finished\n- Job: {manifest["slurm_job"]}; outputs: {O.relative_to(ROOT)}.\n- Reference: supplements 8 (primary) and 3 (sensitivity), gene unions, matched-rank universe; unknown labels preserved.\n- Simulation: 5000 paired stratified bootstrap, simultaneous 171-pair intervals; original gates unchanged.\n- Result: {json.dumps(decision)}\n- Next: visual review of exported figures; no new fits or simulations performed.\n')
    print('COMPLETE',json.dumps(decision),flush=True)
if __name__=='__main__':main()
