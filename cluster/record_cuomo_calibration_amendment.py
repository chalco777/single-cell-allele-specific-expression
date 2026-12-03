"""Record user-directed interpretation changes without altering saved inference."""
import datetime,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
doc=ROOT/'benchmarks/CUOMO_CALIBRATION_INTERPRETATION_20261105.md'
out=ROOT/'benchmarks/results/cuomo_comparison_20261105'
out.mkdir(parents=True,exist_ok=True)
current=out/'CURRENT_INTERPRETATION.md'
current.write_text(doc.read_text())
audit=ROOT/'logs/v3/phasing_download_audit_20261105.json'
listing=ROOT/'literature/source/scdali_5710797/archive_files.txt'
info={'reviewed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'policy':'Universal54/54 pass requirement explicitly withdrawn by user; assess calibration by supported regime, rates/uncertainty and numerical availability.',
 'amendment_sha256':hashlib.sha256(doc.read_bytes()).hexdigest(),
 'no_new_fits_or_simulations':True,'no_HipSci_processing':True}
if audit.exists():info['download_inventory']=json.loads(audit.read_text())
if listing.exists():
    names=listing.read_text().splitlines()
    info['archive_members']=len(names)
    info['archive_phased_matches']=[n for n in names if 'complete_ase_phased' in n.lower()]
    info['archive_ipsc_data_matches']=[n for n in names if 'ipsc_endoderm/data/' in n.lower()]
(ROOT/'logs/v3/calibration_policy_amendment_20261105.json').write_text(json.dumps(info,indent=2)+'\n')
p=ROOT/'PROGRESS.md';text=p.read_text();idx=text.find('\n## ')
assert text.startswith('# Status') and idx>0
head='''# Status

- Updated2026-11-05: user explicitly withdraws the universal54/54 calibration gate as a condition for comparison. Do not require every method to pass every scenario. Current interpretation: benchmarks/CUOMO_CALIBRATION_INTERPRETATION_20261105.md and benchmarks/results/cuomo_comparison_20261105/CURRENT_INTERPRETATION.md.
- Completed comparison job1537121 retains its numerical power/reference tables. Its historical automatic winner decision and universal-gate language are superseded; no raw p-values, model outputs or thresholds were rewritten.
- Calibration is assessed by method-compatible mechanisms and coverage, with type-I/FDR estimates and uncertainty, numerical failures separately, and stress tests disclosed. Invalid-as-rejection is a pessimistic bound, not the observed rate. No new binary approval threshold introduced post-hoc.
- scDALI was given unphased observed ALT; real-data rankings describe that input regime, not best achievable phased scDALI. Search is restricted to a complete ready-to-use public phased Cuomo download; no HipSci/genotype reconstruction.
- All19 methods and protected outputs retained. No new model fits or simulations in this review. Detailed phase download audit: logs/v3/phasing_download_audit_20261105.json; calibration audit: logs/v3/calibration_interpretation_audit_20261105.csv.
'''
entry=f'''\n## [{info['reviewed_utc']}] User-directed calibration and phasing reassessment
- User: search only for a complete usable phased Cuomo download; do not pursue HipSci/reconstruction; stop requiring every method to pass all scenarios.
- Decision: withdrew universal54/54 eligibility veto. Historical numerical results preserved; new amendment and CURRENT_INTERPRETATION.md supersede old gate-based prose/decision, without changing saved p-values.
- Audit: with2000 iid nulls and true error.05, the type-I upper-CI<=.065 rule passes with probability.80947; passing54 independent such tests is about1.1e-5 (illustration, not exact benchmark probability). Thus all-or-nothing is too restrictive as a routine utility criterion.
- Audit: DAESC-BB own named generator coverage3:68 invalid/2000 nulls; valid-fit false-positive rate4.24% versus pessimistic7.5%. At coverage10/30:5.05%/4.95%. scDALI linear own named generator type-I6.30%/4.95%/5.45% and FDR5.48%/3.88%/3.08%. DAESC-Mix low-depth inflation remains visible; not all failures are strictness.
- Fairness: project generators are method-inspired approximations, not exact published simulators. Separate supported observation/design regimes from dispersion/capture stress, uncertainty from effect size, and failures from observed errors; use size-adjusted power only as a separately labelled sensitivity.
- Phasing: checked original Zenodo3625024, scDALI5710797, original GitHub inventories and author notebook paths. Downloaded public scdali_src.tar.gz (557124306bytes) for full inventory inspection; no genotype processing and no HipSci use. Final inventory result recorded in the following entry.
- Next: interpret comparisons by scope and practical tradeoffs, not universal calibration certification. No new fits/simulations scheduled.
'''
p.write_text(head+text[idx:]+entry)
print(json.dumps({'progress_updated':True,'current_interpretation':str(current),'archive_members':info.get('archive_members'),'phase_matches':info.get('archive_phased_matches')}))
