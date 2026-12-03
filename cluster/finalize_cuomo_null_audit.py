"""Check completed audit artifacts and record six-figure review on either host."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[1]
O=ROOT/'benchmarks/results/cuomo_null_audit_20261105'
F=ROOT/'figures/cuomo_20261105'
m=json.loads((O/'manifest.json').read_text())
assert m['H_revision']=='H-dynamic-dispersion-cluster-score-v1' and not m['legacy_H_used']
d=pd.read_csv(O/'null_mechanisms_shared.csv');assert len(d)==19*5*3*4 and d.independent_blocks.eq(200).all()
assert d[d.null_mechanism.eq('basic_BB')].attempted_nulls.eq(26000).all()
assert d[d.null_mechanism.eq('dynamic_precision')].attempted_nulls.eq(4600).all()
f=pd.read_csv(O/'H_fresh_fdr_by_full_scenario.csv')
assert f.stratum_index.nunique()==54 and f.complete.all()
n=pd.read_csv(O/'null_mechanisms_H_fresh.csv')
assert n.missing_nulls.eq(0).all() and n[n.metric.eq('invalid_fraction')].estimate.eq(0).all()
a=pd.read_csv(O/'power_joint_blocks.csv');old=pd.read_csv(ROOT/'benchmarks/results/cuomo_comparison_20261105/power_balanced.csv')
z=a.merge(old,on=['metric','subset','method']);assert len(z)==190 and np.allclose(z.power_x,z.power_y,atol=1e-12)
assert len(pd.read_csv(O/'paired_power_joint_blocks.csv'))==1710
assert len(pd.read_csv(O/'fdr_by_full_scenario.csv'))==19*54
figures=[F/p for p in ['01_candidate_yield_and_overlap','02_read_depth_robustness','03_donor_replication']]
figures += [O/p for p in ['01_reference_agreement','02_calibration_and_power','03_paired_power_differences']]
files=[p.with_suffix(ext) for p in figures for ext in ['.png','.pdf']]
files += [F/'Cuomo_six_figures_H_score_v1.pdf']
assert all(p.exists() and p.stat().st_size>1000 for p in files)
v=json.loads((F/'validation.json').read_text());assert v['checks_passed']==909 and not v['legacy_H_used']
audit={'reviewed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'job':'1537167',
    'H_revision':m['H_revision'],'H_revision_hash':m['H_revision_hash'],'legacy_H_used':False,
    'figure_count':6,'visual_review':'All six regenerated PNGs directly viewed by primary agent; labels/legends/notes unclipped. Combined PDF creation verified six pages.',
    'real_figure_checks':909,'null_laws':5,'joint_replication_blocks':200,'power_means_preserved':190,
    'paired_intervals_checked':1710,'scenario_fdr_rows':1026,'H_fresh_comparable_strata_complete':54,
    'figure_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
    'audit_code_sha256':hashlib.sha256((ROOT/'cluster/cuomo_null_audit.py').read_bytes()).hexdigest()}
(O/'review_validation.json').write_text(json.dumps(audit,indent=2)+'\n')
current=ROOT/'benchmarks/results/cuomo_comparison_20261105/CURRENT_INTERPRETATION.md'
current.write_text('# Current comparison interpretation\n\nSee ../cuomo_null_audit_20261105/CONCLUSION_ES.md and REPORT_ES.md. The null-mechanism audit and common-family-block uncertainty supersede the original all54-pass gate and independent-per-scenario bootstrap. The three comparison figures at this location have been regenerated accordingly. Active H is H_score_v1; legacy H is excluded. Original numeric source tables remain historical.\n')
head='''# Status

- Updated2026-11-05: null-mechanism audit job1537167 completed, six figures regenerated and visually reviewed, combined six-page PDF at figures/cuomo_20261105/Cuomo_six_figures_H_score_v1.pdf.
- H identity confirmed by user and exact revision hashes: H_score_v1 = H-dynamic-dispersion-cluster-score-v1 within generationv3; retired legacy H excluded. All54 fresh comparable H strata are complete; no absent/invalid null outcomes there. Old132-stratum incomplete gate is historical.
- Calibration:5 structural null laws x3 depths,13 repeated basic-null labels;16 generators with alternatives. FDR retains54 full scenarios. Uncertainty uses200 joint family-index blocks across scenarios/methods, not9600 independent scenario-families. No universal pass-everything requirement.
- Evidence: fresh H type-I4.59% basic/4.42% stress; scoped calibration supported, not universal validation. O leads descriptive power but has5.02% basic/7.27% stress type-I. Power points unchanged; paired uncertainty recomputed. No fits/new simulations needed for this rotation-scoped audit.
- Latest report: benchmarks/results/cuomo_null_audit_20261105/CONCLUSION_ES.md; source/audit hashes and tables alongside it. Real scDALI remains unphased; same-cohort published reference is corroboration, not independent truth. No HipSci reconstruction.
'''
p=ROOT/'PROGRESS.md';text=p.read_text();idx=text.find('\n## ');assert idx>0
entry=f'''\n## [{audit['reviewed_utc']}] Null audit and all six figures finalized
- Job1537167 completed; original simulations/results retained; no new observations or fits. Critique clarified:5 null laws,13 basic repetitions,16 alternative generators; FDR depends on alternatives and keeps54 scenarios.
- Reaggregated null rates, numerical failures and pessimistic bounds. Recomputed5000 bootstrap draws with200 joint family blocks across generators/depths/methods;190 power point estimates unchanged,1710 simultaneous paired intervals refreshed,1026 scenario-FDR rows checked.
- H confirmed: {m['H_revision']}, hash{m['H_revision_hash']}; legacy excluded and method IDs unchanged. Fresh H54/54 comparable strata complete, no missing/invalid nulls; basic type-I4.59% (block95%CI4.44–4.74), stress4.42% (4.16–4.67); mean family-FDR0.97%, max2.08% in fresh data. Not a genome-wide guarantee.
- Interpretation: criticism limits diversity claims, not validity of saved experiments. Existing outcomes suffice for scoped rotation comparison; no need to repeat all simulations. Unsupported donor/dependence regimes remain explicit limitations, not universal pass requirements.
- Regenerated and visually viewed all6 PNGs and corresponding PDFs. First3 passed909 checks; remaining3 use active H and new calibration/uncertainty. Six-page vector PDF: figures/cuomo_20261105/Cuomo_six_figures_H_score_v1.pdf.
- Reports: benchmarks/results/cuomo_null_audit_20261105/CONCLUSION_ES.md and REPORT_ES.md; review_validation.json records checks and hashes. Current interpretation pointer updated; old universal-gate decision remains historical. No follow-up fitting/simulation job submitted.
'''
p.write_text(head+text[idx:]+entry)
print(json.dumps({k:v for k,v in audit.items() if k not in ['figure_sha256','visual_review']}))
