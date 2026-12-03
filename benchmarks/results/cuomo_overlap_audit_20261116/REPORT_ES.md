# Comparación de exclusividad: O y DAESC-Mix

Análisis de los 2.707 genes compartidos por 19 métodos, con BH q ≤ 0,05 en el denominador original. No se ajustaron modelos. `gene_level_calls.csv` contiene las llamadas y los q-valores de cada gen; los tres CSV de exclusivos contienen nombres, p/q, estados nativos y rutas originales.

## Resultados

O: 402 candidatos, 5 exclusivos (1,24%); 397 aparecen en otro método y 362 en al menos un método existente. Mix lineal: 387, 18 exclusivos (4,65%). Mix spline: 445, 70 exclusivos (15,73%). A igual universo evaluable (2.634 genes), los exclusivos son 5, 18 y 68, respectivamente; se mantienen los q-valores originales.

O y Mix lineal comparten 291 genes: 96 son de Mix pero no O y 111 de O pero no Mix. O y Mix spline comparten 303: 142 solo Mix respecto de O y 99 solo O respecto de Mix. Exclusivo frente a O no significa exclusivo frente a todos.

Las dos variantes Mix juntas seleccionan 535 genes, 97 exclusivos frente a los otros 17 métodos (18,13%). Al excluir del grupo comparador las cuatro variantes DAESC, los 557 candidatos de la familia DAESC incluyen 114 exclusivos (20,47%).

No es un patrón exclusivo de DAESC: E tiene 61/447 exclusivos (13,65%) y airpart 91/169 (53,85%). airpart usa grupos por día y no la misma hipótesis continua. A top-k iguales sobre los 2.634 genes evaluables, para k=100/200/300/400, O tiene 0/0/0/3 exclusivos; Mix lineal 3/5/8/9; Mix spline 5/10/18/20. Los empates se resuelven por ID y se registran en matched_topk_sensitivity.csv.

## Interpretación

En los mismos 48 escenarios simulados de Recall vs FDR, Mix lineal tiene recall 58,17%, FDR medio 7,16%, máximo 14,72%; Mix spline 61,39%, 9,15%, máximo 24,22%; O 62,56%, 4,20%, máximo 12,14%. Solo las dos variantes Mix superan 5% en el promedio de esta figura. O también supera el nominal en algunos escenarios. Son familias de 13 rasgos y no una estimación de FDR genómico en Cuomo.

La mayor exclusividad de Mix es compatible con una posible inflación de descubrimientos, pero no la confirma: puede reflejar potencia, hipótesis y formas diferentes, y umbrales. O es un omnibus de cuatro componentes y los métodos nuevos comparten estructura estadística; la coincidencia no es replicación independiente. La evidencia de inflación de FDR procede de las simulaciones con verdad conocida.

Hay señales que justifican investigar los exclusivos, sin etiquetarlos como falsos: 15/18 exclusivos de Mix lineal tienen algún otro método con q ≤ 0,10. De los 70 exclusivos de Mix spline, 12 tienen q ≤ 0,01. Entre los exclusivos spline solo 25 están testados en la referencia Cuomo y 5 son positivos, frente a 110/177 de los spline compartidos. Las 45 ausencias de referencia son desconocidas y los no significativos no son negativos confirmados. Además, 28/70 exclusivos spline tienen algún estado nativo distinto de Converged Converged, frente a 5/18 de Mix lineal. Las advertencias numéricas frecuentes no son, por sí solas, evidencia de falsos positivos.

`audit.json` registra las verificaciones y hashes. `original_skyriver_verification.json` compara los p-valores y estados de los 8.121 ajustes originales con las filas usadas en el análisis, y conserva los hashes de sus 327 archivos JSON.
