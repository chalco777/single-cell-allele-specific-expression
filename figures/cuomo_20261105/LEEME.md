# Tres figuras de Cuomo — 5 de noviembre de 2026

Figura adicional `01C_exclusive_shared_candidates.png` / `.pdf`: porcentajes de candidatos exclusivos (rojo, izquierda) y compartidos con al menos otro método (azul, derecha), sumando 100% de la lista de cada método. Se ocultan las barras de H y airpart, pero ambos se mantienen en el cálculo original de los 19 métodos; solo se muestran 17 barras. Se ordena por porcentaje compartido descendente. Se usan las llamadas originales de la figura 1 a BH q ≤ 0,05; los valores exactos están en `plotted_exclusive_shared.csv`, la procedencia en `exclusive_shared_manifest.json` y el generador en `make_exclusive_shared.py`.

Abrir `Cuomo_three_figures.pdf` para las tres páginas, o los PNG para ver cada figura. Cada figura tiene también su PDF vectorial individual. Los rótulos están en inglés para facilitar su presentación. Las figuras describen el análisis primario de pseudotiempo; no mezclan sus resultados con el contraste secundario día 0/día 3, que prueba otra hipótesis.

Actualización: las tres figuras se regeneraron con comprobación explícita de la revisión `H-dynamic-dispersion-cluster-score-v1`, la H correcta dentro de la generación v3. `v1` identifica la revisión del score; no es la H legacy descartada. Se mantienen los identificadores originales, incluida `H_score_v1`. Pasaron909 comprobaciones. La interpretación actual de calibración está en `benchmarks/results/cuomo_null_audit_20261105/REPORT_ES.md`: cinco leyes nulas, FDR por escenario completo y200 bloques conjuntos para la incertidumbre entre escenarios; no se exige54/54 como condición de utilidad. Las marcas históricas de gate no son un veto actual.

## Figura 1: cuántos candidatos aparecen y cuánto coinciden

Archivo: `01_candidate_yield_and_overlap.png` / `.pdf`.

Cada barra cuenta los genes que superan el umbral BH q ≤ 0,05 entre los mismos 2.707 genes del conjunto completo. La corrección BY se conserva en los CSV de respaldo. La matriz compara las listas de candidatos: Jaccard = intersección / unión; 0 indica ninguna coincidencia y 1 listas idénticas. La diagonal es 1 por definición y no aporta validación.

Literalmente: E señala 447 genes, A 374 y H score v1 20. A y E comparten 342 genes y entre ambos señalan 479: su Jaccard es 342/479 = 0,714. Señalar muchos genes y coincidir con otros métodos son propiedades diferentes. H y airpart muestran perfiles de coincidencia distintos; airpart agrupa por día, por lo que tampoco prueba exactamente la misma hipótesis continua que otros métodos.

Es fiable como recuento y comparación de las listas guardadas: todos los métodos aparecen, no seleccionamos el ganador y verificamos los valores por gen. No demuestra qué genes son verdaderos positivos. Los métodos tienen hipótesis y modelos diferentes; dos métodos pueden coincidir en un sesgo. Un q ≤ 0,05 no significa que cada gen tenga un 95% de probabilidad de ser real. BY tampoco repara p-valores mal calibrados. Los resultados nuevos no tienen una validación global aprobada en estas tablas; H conserva el gate `incomplete`.

Hay advertencias nativas en 497 filas de airpart y entre 2.626 y 2.655 filas de las variantes DAESC, sobre 2.707 genes. Una advertencia no equivale automáticamente a un ajuste fallido, pero estos resultados numéricos retenidos requieren prudencia. Su mera presencia en la figura no certifica convergencia.

## Figura 2: qué ocurre al reducir la profundidad

Archivo: `02_read_depth_robustness.png` / `.pdf`.

Panel A: de los candidatos del conjunto completo, qué fracción sigue siendo candidata al conservar el 50% o el 25% de las lecturas. El denominador permanece fijo en los candidatos originales; un gen no evaluable no desaparece del denominador. Panel B: de los 2.707 genes iniciales, qué fracción conserva un p-valor utilizable, después de los filtros de elegibilidad y validez.

Literalmente, A conserva 200/374 = 53,5% de sus candidatos a media profundidad y 93/374 = 24,9% a un cuarto. Tiene p-valores utilizables para 2.379/2.707 y 1.591/2.707 genes, respectivamente. La pérdida de candidatos combina menor evidencia estadística y menor evaluabilidad: la figura no identifica por sí sola la contribución causal de cada una.

Es fiable como sensibilidad de este análisis al recorte guardado de lecturas: comparamos los mismos identificadores y conservamos ausencias e inválidos en los denominadores. No es una réplica independiente: las versiones reducidas proceden de los mismos datos. Solo hay una realización guardada por profundidad; no estimamos variación entre recortes repetidos. No añadimos intervalos de confianza que pudieran aparentar esa precisión. Una retención alta tampoco demuestra mayor exactitud: depende del tamaño y composición de la lista original, del efecto y del método.

## Figura 3: qué significa realmente la replicación entre donantes

Archivo: `03_donor_replication.png` / `.pdf`.

Se parte de los candidatos seleccionados en entrenamiento, no de los candidatos del conjunto completo de la figura 1. Verde: vuelven a superar BH q ≤ 0,05 en los donantes reservados, corrigiendo únicamente entre los candidatos de entrenamiento evaluables allí. Naranja: se pudieron evaluar, pero no superaron ese criterio. Gris: no se pudieron evaluar con el procedimiento y filtros guardados. La tabla muestra recuentos y dos denominadores.

Literalmente, A selecciona 97 candidatos en entrenamiento. Solo 7 son evaluables en los donantes reservados y 6 superan el criterio: 6/7 = 85,7% entre evaluables, pero 6/97 = 6,2% de la lista inicial. H selecciona 2, solo 1 es evaluable y ese 1 supera el criterio: 1/1 entre evaluables y 1/2 respecto de la lista inicial. No es evidencia suficiente para declarar a H superior.

Los datos reservados solo tienen 17 genes elegibles en total, antes de intersectar con las listas de cada método. El gris no demuestra fracaso biológico; muestra ausencia de una prueba utilizable en esta evaluación. El contraste de replicación guardado exige significación, pero no coincidencia en dirección del efecto. No lo presentamos como replicación direccional.

Es fiable como auditoría de lo que ocurrió en la partición guardada. Su alcance biológico es limitado: conjuntos evaluables pequeños y seleccionados, dependencia entre genes y ninguna cohorte externa. F reutiliza información transductiva: información derivada de datos que incluyen el conjunto reservado; su fila no constituye validación independiente. Esta revisión no vuelve a auditar los archivos originales de asignación de donantes ni los ajustes desde los datos brutos.

## Procedencia y revisión

- Tablas descargadas de `skyriver:~/sc2_project_20261030_full/benchmarks/results/v3_publication/`; informe generado el 4 de noviembre de 2026 a las 23:59:09 UTC. Copias exactas utilizadas en `source_tables/`.
- `make_figures.py` reconstruye las figuras sin ajustar modelos, simular ni cambiar el clúster. Desde la raíz del proyecto: `.envs/ase-novel/bin/python figures/cuomo_20261105/make_figures.py`.
- `validation.json` guarda los hashes SHA-256 de las fuentes y las 898 comprobaciones: claves únicas, universo fijo, BH desde p-valores, candidatos, p-valores utilizables, Jaccard, retención y replicación recalculada con BH en el conjunto seleccionado.
- Las 51.433 filas del conjunto completo tienen `provenance_compatible=True` en el exportador. Esto es una anotación de compatibilidad del informe; no equivale a una revisión independiente de toda la cadena desde los datos crudos.
- Los CSV `plotted_*` contienen los valores de las figuras. Se revisaron visualmente los tres PNG: etiquetas, límites, leyendas, notas, alineación y ausencia de recortes. PNG a 300 dpi; PDF con texto vectorial.
- Los valores son descriptivos de este estudio observacional. Ninguna de las figuras demuestra causalidad, control efectivo del FDR en Cuomo o superioridad validada de un método.

Mensaje defendible para la reunión: la lista de candidatos depende del método y de la profundidad, y la evaluación actual entre donantes está muy limitada por elegibilidad. Estas figuras permiten discutir esos resultados sin convertir las limitaciones en evidencia de éxito o de fracaso biológico.

## Actualización de presentación — 16 de noviembre de 2026

Las figuras 1–3 se regeneraron sin notas al pie, con H como etiqueta visible. La figura 1 muestra solo barras BH q ≤ 0,05 y un heatmap Jaccard azul (0), verde (0,5), rojo (1). Los valores numéricos no cambiaron. La revisión y el hash de H coinciden con los del análisis de calibración en figures/calibracion_20261108/; validation.json guarda las comprobaciones y procedencia. Se actualizaron los PDF de tres y seis páginas y se guardó la versión previa en _previous_20261117T003353Z_layout/.

Valores: plotted_candidate_counts.csv (recuentos), plotted_jaccard.csv (matriz), plotted_thinning.csv (numerador, denominador y estimate de retención), plotted_replication.csv (recuentos de entrenamiento, evaluables y replicados). Para la disponibilidad de p-valores del panel 2B, source_tables/method_summary.csv contiene usable y expected; la fracción es usable/expected. Para replicación entre evaluables, la fracción es numerator/n_tested; respecto de los candidatos iniciales, numerator/denominator. Los identificadores internos, incluido H_score_v1, se conservan para trazabilidad.


## Paneles individuales — 16 de noviembre de 2026

Se retiraron los tres subtítulos, el paréntesis de airpart y el asterisco visible de F. Esto cambia la presentación: F sigue usando inferencia transductiva de pesos que incluye donantes reservados, según benchmarks/PROTOCOL_v3.md; su replicación no se convierte en validación independiente al retirar el asterisco. La hipótesis de airpart sigue siendo la de sus grupos por día, aunque se simplifique la etiqueta.

Cada panel tiene PNG y PDF propios: 01A_candidate_counts, 01B_candidate_overlap, 02A_candidate_retention, 02B_pvalue_availability, 03A_donor_replication y 03B_replication_table. El panel 3B incluye los nombres de los métodos para poder interpretarlo por separado. Los tres montajes y sus PDF conjuntos se conservan actualizados.

H selecciona 20 candidatos a BH q ≤ 0,05. Los 20 también son candidatos de A, E, DAESC-BB lineal y scDALI lineal. Su Jaccard con A es 20/374=0,0535 y con E 20/447=0,0447: el azul se explica por la lista corta, aunque todos los candidatos de H estén contenidos en esas listas. D comparte 12 candidatos con H; su Jaccard es 12/91=0,1319. A y E comparten 342 candidatos, unión 479, Jaccard 0,7140. Ninguna de estas coincidencias establece precisión biológica.

En simulaciones, la potencia BH familiar media de H es 0,415, frente a 0,588 de A y 0,626 de O. La average precision de H es 0,696, 0,825 y 0,880 a profundidad 3, 10 y 30, respectivamente, según figures/calibracion_20261108/06_average_precision.csv. Son simulaciones y resúmenes sobre umbrales distintos; no predicen el número real de genes, ni prueban la precisión de los 20 candidatos de Cuomo. La menor detección a BH puede coexistir con buen ranking precision–recall, especialmente a profundidad alta.
