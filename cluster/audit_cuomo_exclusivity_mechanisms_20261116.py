"""Check competing explanations for exclusivity without treating it as truth.

Audit E's score components, the implemented airpart contrast, depth sensitivity,
and paired family-level FDR uncertainty. No model fits or new simulated counts.
"""
from pathlib import Path
import hashlib
import json
import shlex
import subprocess

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'benchmarks/results/cuomo_exclusivity_mechanisms_20261116'
SRC = ROOT/'figures/cuomo_20261105/source_tables'
METHODS = ['E', 'airpart_day', 'O', 'daesc_mix_linear', 'daesc_mix_spline']


def save(name, data):
    pd.DataFrame(data).to_csv(OUT/(name+'.csv'), index=False)


def original_and_family_audit(data, generators):
    requests = {}
    for row in data[data.method.isin(['E', 'airpart_day'])].itertuples():
        raw = json.loads(row.saved_row_json)
        requests.setdefault(row.source_path, []).append(dict(
            gene_id=row.gene_id, pvalue=raw.get('pvalue'),
            status=raw.get('status'), source_hash=row.source_hash))
    payload = dict(expected=requests, methods=METHODS, generators=generators)
    remote = r'''
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import hashlib,json,math,sys
request=json.load(sys.stdin);root=Path.home()/'sc2_project_20261030_full'
sys.path.insert(0,str(root/'.envs/v3-report-libs'))
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
errors=[];files=[];checked=0
def same(a,b):
    if a is None or b is None:return a is None and b is None
    return a==b or (math.isnan(a) and math.isnan(b))
for relative, expected in request['expected'].items():
    p=root/relative;raw=p.read_bytes();chunk=json.loads(raw)
    rows={r['gene_id']:r for r in chunk['rows']}
    files.append({'file':relative,'sha256':hashlib.sha256(raw).hexdigest()})
    for e in expected:
        checked+=1;r=rows.get(e['gene_id'])
        if r is None or not same(r.get('pvalue'),e['pvalue']) or r.get('status')!=e['status']:
            errors.append({'file':relative,'gene_id':e['gene_id'],'reason':'row mismatch'})
        if chunk.get('provenance',{}).get('source')!=e['source_hash']:
            errors.append({'file':relative,'gene_id':e['gene_id'],'reason':'code provenance mismatch'})
families=[];family_files=[];optimizer_sensitivity=[]
def reject(p):
    ix=np.argsort(p,axis=1);ps=np.take_along_axis(p,ix,axis=1)
    qs=np.minimum(1,np.minimum.accumulate((ps*13/np.arange(1,14))[...,::-1],axis=1)[...,::-1])
    result=np.zeros(p.shape,dtype=bool)
    np.put_along_axis(result,ix,qs<=.05,axis=1)
    return result
for coverage in [3,10,30]:
    for generator in request['generators']:
        relative='benchmarks/results/v3_publication/simulation/families/coverage_'+str(coverage)+'_'+generator+'.parquet'
        p=root/relative
        raw=p.read_bytes()
        family_files.append({'file':str(p.relative_to(root)),'sha256':hashlib.sha256(raw).hexdigest()})
        f=pd.DataFrame(pq.read_table(p,columns=['method','family','fdp','alpha']).to_pydict())
        f=f[f.method.isin(request['methods']) & f.alpha.eq(.05)].copy()
        assert len(f)==5*200 and not f.duplicated(['method','family']).any()
        f['coverage']=coverage;f['generator']=generator
        families.append(f[['method','family','fdp','coverage','generator']])
        rows=root/('benchmarks/results/v3_publication/simulation/rows/coverage_'+str(coverage)+'_'+generator+'.parquet')
        cols=['method','gene_id','family','truth_effect','pvalue','usable_p','status']
        d=pd.DataFrame(pq.read_table(rows,columns=cols).to_pydict())
        for method in ['daesc_mix_linear','daesc_mix_spline']:
            z=d[d.method.eq(method)].sort_values(['family','gene_id'])
            assert len(z)==2600 and z.groupby('family').size().eq(13).all()
            pp=np.where(z.usable_p,z.pvalue,1.).reshape(200,13)
            alt=z.truth_effect.ne(0).to_numpy().reshape(200,13)
            converged=z.status.eq('Converged Converged').to_numpy().reshape(200,13)
            for policy,pvalues in [('numeric_native',pp),('both_fits_converged',np.where(converged,pp,1.))]:
                call=reject(pvalues);fp=(call&~alt).sum(axis=1);tp=(call&alt).sum(axis=1);den=fp+tp
                fdp=np.divide(fp,den,out=np.zeros(200,dtype=float),where=den>0)
                fdrmean=float(fdp.mean())
                if policy=='numeric_native':
                    assert np.isclose(fdrmean,f[f.method.eq(method)].fdp.mean(),rtol=1e-12,atol=1e-12)
                optimizer_sensitivity.append({'method':method,'coverage':coverage,'generator':generator,'policy':policy,
                    'fdr':fdrmean,'recall':float((tp/3).mean()),'fp':int(fp.sum()),'tp':int(tp.sum()),
                    'false_discoveries_without_both_converged':int((call&~alt&~converged).sum()),
                    'fraction_all_fits_both_converged':float(converged.mean())})
f=pd.concat(families,ignore_index=True)
reference=pd.read_csv(root/'benchmarks/results/cuomo_null_audit_20261105/fdr_by_full_scenario.csv')
scenario=f.groupby(['method','coverage','generator']).fdp.mean().rename('from_families').reset_index()
joined=scenario.merge(reference,on=['method','coverage','generator'],validate='one_to_one')
assert len(joined)==5*48 and np.allclose(joined.from_families,joined.estimate,rtol=1e-12,atol=1e-12)
vectors=f.groupby(['method','family']).fdp.mean().unstack('method').reindex(index=range(200),columns=request['methods'])
assert vectors.shape==(200,5) and vectors.notna().all().all()
rng=np.random.default_rng(20261116)
weights=rng.multinomial(200,np.full(200,1/200),size=10000)
observed=vectors.mean(axis=0).to_numpy();draws=weights@vectors.to_numpy()/200
intervals=[]
for j,method in enumerate(request['methods']):
    lo,hi=np.quantile(draws[:,j],[.025,.975])
    intervals.append({'method':method,'mean_fdr':float(observed[j]),'ci_low':float(lo),'ci_high':float(hi)})
ii,jj=np.triu_indices(5,1)
differences=observed[ii]-observed[jj]
boot=draws[:,ii]-draws[:,jj]
sd=boot.std(axis=0,ddof=1)
critical=float(np.quantile(np.max(np.abs((boot-differences)/sd),axis=1),.95))
pairs=[]
for k,(i,j) in enumerate(zip(ii,jj)):
    pairs.append({'method_a':request['methods'][i],'method_b':request['methods'][j],
        'difference':float(differences[k]),'simultaneous_low':float(differences[k]-critical*sd[k]),
        'simultaneous_high':float(differences[k]+critical*sd[k])})
print(json.dumps({'real_files_checked':len(files),'real_rows_checked':checked,'mismatches':errors,
    'real_source_files':files,'family_files':family_files,'family_rows':len(f),
    'scenario_means_reproduced':len(joined),'family_blocks':200,'bootstrap_draws':10000,
    'bootstrap_seed':20261116,'mean_fdr_intervals':intervals,'paired_fdr_differences':pairs,
    'optimizer_sensitivity':optimizer_sensitivity,
    'uncertainty':'Common family-index blocks across all 48 mixed scenarios and all five methods; conditional on saved simulation design. Pairwise intervals simultaneous across ten comparisons.'}))
'''
    executable='/home/adrianc/sc2_project_20261030_full/.envs/cluster-main/bin/python'
    result = subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=15',
        '-o','ServerAliveInterval=10','-o','ServerAliveCountMax=2','skyriver',
        shlex.quote(executable)+' -c '+shlex.quote(remote)],
        input=json.dumps(payload), capture_output=True, text=True, timeout=180)
    if result.returncode:
        raise RuntimeError(result.stderr)
    audit=json.loads(result.stdout)
    (OUT/'original_and_family_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    assert not audit['mismatches'] and audit['real_rows_checked']==5414 and audit['real_files_checked']==218
    save('mean_fdr_block_intervals',audit['mean_fdr_intervals'])
    save('paired_fdr_simultaneous_differences',audit['paired_fdr_differences'])
    save('optimizer_sensitivity_by_scenario',audit['optimizer_sensitivity'])
    sensitivity=pd.DataFrame(audit['optimizer_sensitivity']).groupby(['method','policy']).agg(
        mean_fdr=('fdr','mean'),mean_recall=('recall','mean'),fp=('fp','sum'),tp=('tp','sum'),
        fp_without_both_converged=('false_discoveries_without_both_converged','sum'),
        fraction_all_fits_both_converged=('fraction_all_fits_both_converged','mean')).reset_index()
    save('optimizer_sensitivity_summary',sensitivity)
    return audit


def main():
    OUT.mkdir(exist_ok=True)
    data=pd.read_parquet(SRC/'pseudotime_full.parquet')
    calls=data.pivot(index='gene_id',columns='method',values='candidate')
    support=calls.sum(axis=1)
    unique={m:set(calls.index[calls[m]&support.eq(1)]) for m in METHODS}
    q=data.pivot(index='gene_id',columns='method',values='q_bh')
    ref=pd.read_csv(ROOT/'benchmarks/results/cuomo_comparison_20261105/reference_labels_supp8.csv').set_index('gene_id')
    summaries=[]
    for method in METHODS:
        z=data[data.method.eq(method)].set_index('gene_id').loc[sorted(unique[method])]
        r=ref.reindex(z.index);known=r.positive.notna()
        others=q.loc[z.index].drop(columns=method).min(axis=1)
        summaries.append(dict(method=method,candidates=int(calls[method].sum()),exclusive=len(z),
            median_q=float(z.q_bh.median()),strong_q_le_01=int(z.q_bh.le(.01).sum()),
            other_method_q_le_10=int(others.le(.1).sum()),reference_tested=int(known.sum()),
            reference_positive=int(r.loc[known,'positive'].astype(bool).sum()),
            reference_unknown=int((~known).sum()),native_warning=int(z.native_warning_or_nonconvergence.sum()),
            native_both_converged=int(z.status.eq('Converged Converged').sum())))
        z.reset_index()[['gene_id','pvalue','q_bh','status','warnings','source_path']].to_csv(OUT/(method+'_exclusive_details.csv'),index=False)
    save('exclusive_gene_quality',summaries)
    retention=[]
    for view in ['reads_half','reads_quarter','heldout']:
        z=pd.read_parquet(SRC/('pseudotime_'+view+'.parquet'))
        for method in METHODS:
            original=data[data.method.eq(method)&data.gene_id.isin(unique[method])]
            for label,ids in [('all',set(original.gene_id)),('q_le_01',set(original.loc[original.q_bh.le(.01),'gene_id'])),
                              ('q_gt_01',set(original.loc[original.q_bh.gt(.01),'gene_id']))]:
                x=z[z.method.eq(method)&z.gene_id.isin(ids)]
                retention.append(dict(view=view,method=method,full_q_group=label,original_exclusive=len(ids),
                    eligible=int(x.eligible.sum()),usable=int(x.usable_p.sum()),retained=int(x.candidate.sum())))
    save('exclusive_depth_and_heldout',retention)
    A=data[data.method.eq('A')].set_index('gene_id')
    components=[]
    for row in data[data.method.eq('E')&data.gene_id.isin(unique['E'])].itertuples():
        e=json.loads(row.saved_row_json)['diagnostics']['analytic']
        a=json.loads(A.loc[row.gene_id,'saved_row_json'])['diagnostics']['analytic']
        components.append(dict(gene_id=row.gene_id,E_fixed=e['fixed_pvalue'],E_het=e['donor_slope_pvalue'],
            A_fixed=a['fixed_pvalue'],A_het=a['donor_slope_pvalue'],E_rank=e['state_rank'],A_rank=a['state_rank']))
    components=pd.DataFrame(components)
    assert len(components)==61 and np.allclose(components.E_het,components.A_het,rtol=1e-10,atol=1e-12)
    save('E_vs_A_score_components',components)
    fdr=pd.read_csv(ROOT/'benchmarks/results/cuomo_null_audit_20261105/fdr_by_full_scenario.csv')
    mixed=fdr[~fdr.generator.isin(['variance_only','capture_confounded'])]
    risk=[]
    for method in METHODS:
        z=mixed[mixed.method.eq(method)]
        own='DAESC_Mix' if method.startswith('daesc_mix') else 'airpart' if method=='airpart_day' else method
        risk.append(dict(method=method,mean_fdr=float(z.estimate.mean()),max_fdr=float(z.estimate.max()),
            scenarios_above_nominal=int(z.estimate.gt(.05).sum()),
            scenarios_pointwise_lower_above_nominal=int(z.ci_low.gt(.05).sum()),
            mean_excluding_own_generator=float(z.loc[~z.generator.eq(own),'estimate'].mean())))
    save('fdr_scenario_consistency',risk)
    null=pd.read_csv(ROOT/'benchmarks/results/cuomo_null_audit_20261105/null_macro_shared.csv')
    save('null_basic_and_stress',null[null.method.isin(METHODS)&null.subset.isin(['basic','stress'])])
    generators=mixed.generator.drop_duplicates().tolist()
    remote=original_and_family_audit(data,generators)
    audit=dict(new_model_fits=0,new_simulated_counts=0,methods=METHODS,
        exclusive_E_fixed_component_smaller=int((components.E_fixed<components.E_het).sum()),
        exclusive_E_fixed_improves_over_A=int((components.E_fixed<components.A_fixed).sum()),
        exclusive_E_heterogeneous_component_matches_A=61,
        E_hypothesis='Spline trajectory plus three learned donor-factor-by-state interactions; target chromosome excluded.',
        airpart_hypothesis='Categorical day0/day1/day2/day3 plus fixed donor covariates; no cross-gene partitioning in this nogroup run.',
        read_thinning_is_independent_replication=False,
        FDR_family_bootstrap=remote['mean_fdr_intervals'],
        real_original_rows_checked=remote['real_rows_checked'],
        source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(pd.DataFrame(summaries).to_string(index=False))
    print(pd.DataFrame(risk).to_string(index=False))
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    main()
