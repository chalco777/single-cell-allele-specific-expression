# Comparación de Cuomo: resultados guardados

No validated winner; separate reference agreement, calibration and descriptive power.

Líder descriptivo de potencia BH en simulación: **O**. Modelos que cumplen todos los requisitos de calibración: [].

## Referencia publicada y cobertura

reference,raw_rows,tested_genes,positive_genes,matched_frozen_genes,common_valid_genes,common_positive_genes,aggregation,positive_definition
supp8,3972,2881,641,958,931,269,any published positive SNP-gene pair; unlisted genes unknown,"qval < .10, factor pseudotime"
supp3,4824,3240,576,961,934,253,any published positive SNP-gene pair; unlisted genes unknown,dynamic_qtl TRUE

Suplemento 8 es primario: factor pseudotime y qval < .10. Se agrega cualquier pareja positiva por gen; no se recalcula el q publicado.
Suplemento 3 es sensibilidad: dynamic_qtl TRUE. No equivalen a los 899 efectos citados en otra sección/diseño del artículo.
Ausente = desconocido. No significativo en referencia = no demostrado, no negativo biológico. Misma cohorte y ASE: corroboración no independiente.

## Coincidencia a igual tamaño: top 100 (primario)

method,hits,universe,positive_universe,tie_min_hits,tie_max_hits
scdali_rbf,78,931,269,78,78
scdali_linear,78,931,269,78,78
J,78,931,269,78,78
B,77,931,269,77,77
C,76,931,269,76,76
F,75,931,269,75,75
A,74,931,269,74,74
O,73,931,269,73,73
I,72,931,269,72,72
M,71,931,269,71,71
E,71,931,269,71,71
daesc_mix_spline,71,931,269,71,71
daesc_bb_linear,70,931,269,70,70
daesc_mix_linear,70,931,269,70,70
daesc_bb_spline,70,931,269,70,70
H_score_v1,66,931,269,66,66
N,65,931,269,65,65
D,58,931,269,58,58
airpart_day,34,931,269,34,34


## Calibración y potencia

method,passing_scenarios,expected_scenarios,complete,official_gate,eligible_for_superiority_claim,max_type_i_upper,max_fdr_upper
A,40,54,True,untested_or_failed,False,0.1730006500093815,0.375
B,29,54,True,untested_or_failed,False,0.09796483062653523,0.155
C,33,54,True,untested_or_failed,False,0.4055182804671795,0.155
D,28,54,True,untested_or_failed,False,0.0750467261459507,0.11
E,36,54,True,untested_or_failed,False,0.17817008585878125,0.4
F,30,54,True,untested_or_failed,False,0.10444824710362034,0.145
H_score_v1,51,54,True,incomplete,False,0.07235418640481744,0.041999999999999996
I,33,54,True,untested_or_failed,False,0.07612242100568228,0.12
J,51,54,True,untested_or_failed,False,0.11181109845692967,0.19
M,52,54,True,untested_or_failed,False,0.049072605855066405,0.12
N,28,54,True,untested_or_failed,False,0.07397028476460826,0.12
O,30,54,True,untested_or_failed,False,0.1630454458974477,0.37
airpart_day,19,54,True,not_applicable_existing,False,0.10757946171354343,0.2051249999999993
daesc_bb_linear,17,54,True,not_applicable_existing,False,0.10546104438189775,0.155
daesc_bb_spline,15,54,True,not_applicable_existing,False,0.11075382395761238,0.225
daesc_mix_linear,0,54,True,not_applicable_existing,False,0.1694189425511638,0.485
daesc_mix_spline,0,54,True,not_applicable_existing,False,0.3007032257316619,0.815
scdali_linear,11,54,True,not_applicable_existing,False,0.07827163455702424,0.115
scdali_rbf,8,54,True,not_applicable_existing,False,0.08149023713526121,0.105

Los intervalos simultáneos corrigen 171 pares dentro de cada métrica/subconjunto. Los subconjuntos y la métrica ajustada son sensibilidades, no confirmaciones adicionales.
No se asume que una diferencia no significativa pruebe equivalencia. Sin pasar calibración, una ventaja de potencia no certifica superioridad.
Bootstrap condicionado a estos generadores; no prueba generalización a otra cohorte ni control genómico de FDR. BH se aplica en familias simuladas de 13 rasgos.

## Figuras

01_reference_agreement: recuperación de referencia a igual número seleccionado; 02_calibration_and_power: validez antes de potencia; 03_paired_power_differences: intervalos del líder descriptivo frente a todos.

## Reproducibilidad

Job SLURM: 1537121; 5000 bootstrap pareados estratificados; semilla 20261105; ningún ajuste nuevo.
Fuentes y hashes en manifest.json; valores completos en CSV. Advertencias nativas y desconocidos se conservan en reference_candidate_overlap.csv.
