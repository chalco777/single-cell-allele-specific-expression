"""Validate saved comparison outputs and record the completed visual review."""
from pathlib import Path
import datetime, hashlib, json
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
O=ROOT/'benchmarks/results/cuomo_comparison_20261105'
m=json.loads((O/'manifest.json').read_text());verified=[];unavailable=[]
for name,expected in m['source_sha256'].items():
    p=ROOT/name
    if not p.exists():unavailable.append(name);continue
    assert hashlib.sha256(p.read_bytes()).hexdigest()==expected, name
    verified.append(name)
p=pd.read_csv(O/'power_balanced.csv');d=pd.read_csv(O/'paired_power_simultaneous.csv')
assert len(d)==171*2*5 and not d.duplicated(['metric','subset','method','comparator']).any()
for (metric,subset),rows in d.groupby(['metric','subset']):
    means=p.query('metric == @metric and subset == @subset').set_index('method').power
    assert len(rows)==171
    assert np.allclose(rows.difference,[means[a]-means[b] for a,b in zip(rows.method,rows.comparator)],atol=1e-12)
    assert (rows.simultaneous_low<=rows.difference).all() and (rows.simultaneous_high>=rows.difference).all()
c=pd.read_csv(O/'reference_topk.csv');g=pd.read_csv(O/'reference_gene_rankings.csv')
for _,z in c.iterrows():
    a=g[g.reference.eq(z.reference)&g.method.eq(z.method)].sort_values('rank').head(z.k)
    assert len(a)==z.k and int(a.positive.sum())==z.hits
    assert z.tie_min_hits<=z.hits<=z.tie_max_hits
gate=pd.read_csv(O/'calibration_decision.csv');assert not gate.eligible_for_superiority_claim.any()
decision=json.loads((O/'decision.json').read_text());assert decision['validated_winner'] is None
closest=pd.read_csv(O/'leader_paired_intervals.csv').query('comparator == "daesc_mix_spline"').iloc[0]
review=f'''# Lectura para la reunión: comparación de modelos de Cuomo

El trabajo SLURM1537121 terminó. No se volvieron a ajustar modelos ni a generar datos simulados. Las tres figuras PNG se revisaron visualmente: etiquetas, leyendas, ejes, notas y ausencia de recortes. Los PDF individuales conservan texto vectorial.

**No hay un ganador validado con los criterios actuales.** Sí hay líderes para tareas distintas:

- Concordancia con la referencia, seleccionando100 genes entre los mismos931 genes evaluables: J, scDALI linear y scDALI RBF recuperan78/100 genes publicados; B77, C76, A74, O73. Esta comparación no es una estimación de precisión verdadera. Los269 positivos publicados en ese universo derivan de ASE de la misma cohorte.
- Potencia descriptiva simulada, BH en familias de13 rasgos: O62,56%; DAESC-Mix spline61,39%; A58,82%. O supera al resto en el promedio simulado, con intervalos simultáneos entre los171 pares. Su ventaja sobre DAESC-Mix spline es{100*closest.difference:.2f} puntos porcentuales; intervalo simultáneo95% [{100*closest.low:.2f}, {100*closest.high:.2f}]. No alcanza los5 puntos exigidos en el protocolo.
- Control del error: ninguno aprueba54/54 escenarios. M aprueba52/54; H score v1 y J51/54; O30/54. Pasar más escenarios es descriptivo: no sustituye aprobar el gate ni demuestra que un método sea universalmente mejor. La confirmación más amplia de H sigue marcada incomplete.

Una ventaja de potencia sin calibración puede deberse en parte a más falsos positivos. Por eso no recomendamos declarar a O ganador. Tampoco basta que J/scDALI encabecen el top100 de referencia: son diferencias pequeñas en una referencia parcial y no independiente, y el orden cambia según el tamaño seleccionado.

## Qué permiten decidir los resultados existentes

Son suficientes para cuantificar concordancia, sensibilidad y diferencias de potencia bajo el diseño simulado, y para concluir que todavía no se cumplen los requisitos registrados de superioridad. No basta descargar una referencia para convertirlos en una prueba de exactitud en datos reales. Para una afirmación más fuerte, queda identificar y resolver las causas de los fallos de calibración y confirmar cualquier revisión en simulaciones nuevas separadas de desarrollo, además de evidencia biológica independiente. Eso requeriría un trabajo posterior; no se cambió ningún modelo ni umbral en esta comparación.

## Archivos

1. `01_reference_agreement.png` / `.pdf`: comparar coincidencias a igual número de genes, referencia principal y sensibilidad.
2. `02_calibration_and_power.png` / `.pdf`: distinguir control del error de capacidad de detectar efectos.
3. `03_paired_power_differences.png` / `.pdf`: magnitud e incertidumbre de la ventaja descriptiva de O.

`REPORT_ES.md` tiene el detalle; `decision.json` la conclusión; `manifest.json` las fuentes y parámetros. La inferencia bootstrap es condicional a los generadores guardados, no una garantía exacta o universal. Los5 subconjuntos y la métrica ajustada son sensibilidades, no confirmaciones independientes; los intervalos corrigen los171 pares dentro de cada métrica/subconjunto.
'''
(O/'REVIEW_ES.md').write_text(review)
audit={'reviewed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'slurm_job':'1537121',
       'source_hashes_verified':verified,'source_files_not_local':unavailable,'paired_rows_validated':len(d),
       'reference_points_recounted':len(c),'visual_review':'All 3 PNGs viewed by primary agent; no cropped labels/legends; PDF uses same layout.',
       'output_sha256':{x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(O.iterdir()) if x.is_file() and x.name!='review_validation.json'}}
(O/'review_validation.json').write_text(json.dumps(audit,indent=2)+'\n')
entry=f'''\n## [{audit['reviewed_utc']}] Cuomo comparison completed and reviewed
- Job1537121 completed; downloads: original Cuomo supplements3/8 and descriptions. Outputs: benchmarks/results/cuomo_comparison_20261105/.
- Fair comparison: all19 active methods,931 common-valid reference-tested genes with269 published positives; primary supplement8, sensitivity supplement3. Unknowns preserved; same-cohort evidence explicitly non-independent.
- Computation:5000 paired stratified family bootstrap;9600 independent saved13-feature families for all-generator power;171 simultaneous pairs within each metric/subset. No fits/new simulations; unchanged gates.
- Results: top100 reference J/scDALI linear/scDALI RBF78/100; descriptive simulated BH power O62.56% vs DAESC-Mix spline61.39%; no validated winner (none pass54/54 calibration; O30/54, gain1.17pp<5pp).
- Review: all3 PNGs visually inspected;1710 paired comparison rows and190 reference curve points independently checked. Source hashes verified where present; review_validation.json records exact coverage.
- Next: calibration failure diagnosis and independent confirmation would be needed before claiming superiority; no model repair scheduled. See REVIEW_ES.md and REPORT_ES.md.
'''
progress=ROOT/'PROGRESS.md';text=progress.read_text();boundary=text.find('\n## ')
assert text.startswith('# Status') and boundary>0
status='''# Status

- Updated2026-11-05: original computational arrays and publication report completed. Saved-output comparison job1537121 completed and its3 figures visually reviewed; no new model fits or simulations.
- Active project: /home/adrianc/sc2_project_20261030_full. Comparison outputs: benchmarks/results/cuomo_comparison_20261105/; publication source: benchmarks/results/v3_publication/.
- Reference: original Cuomo supplement8 pseudotime q<.10 primary, supplement3 flags sensitivity;931 common-valid genes,269 reference positives; partial same-cohort corroboration, not exhaustive independent truth.
- Result: no validated winner. O leads descriptive simulated BH power62.56% but passes30/54 calibration scenarios and improves1.17pp over best existing baseline (<5pp protocol). J and scDALI variants tie78/100 reference hits at top100; no independent accuracy claim.
- Original thresholds, source results, inputs and protected workflows unchanged. Plan: benchmarks/CUOMO_COMPARISON_20261105.md; interpretation and exact audit: REVIEW_ES.md and review_validation.json in comparison output.
- Next: diagnose calibration failures and design independent confirmation before any future superiority claim. No repair/refitting jobs submitted in this comparison.
'''
progress.write_text(status+text[boundary:]+entry)
print(json.dumps({'verified_source_files':len(verified),'not_local':len(unavailable),'paired_checks':len(d),'reference_checks':len(c),'closest_O_interval':closest.to_dict()}))
