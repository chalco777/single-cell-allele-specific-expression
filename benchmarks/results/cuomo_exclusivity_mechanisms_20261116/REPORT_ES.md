# E, airpart y DAESC-Mix: qué explica la exclusividad y qué no

Análisis posterior sobre los mismos 2.707 genes y las mismas llamadas BH q ≤ 0,05. Se revisaron la implementación, los componentes guardados de E, los exclusivos por método, la reducción de lecturas y las familias simuladas originales. No se reajustaron modelos ni se generaron nuevos conteos simulados. Se verificaron en Skyriver 5.414 filas originales adicionales de E/airpart en 218 archivos, sin discrepancias. Se reprodujeron 240 medias método–escenario desde 48.000 registros de FDP familiar (5 métodos × 48 escenarios × 200 familias).

## Distinciones defendibles

**airpart:** esta implementación contrasta día0/día1/día2/día3 como categorías e incluye donante como covariable fija. No prueba la misma función de pseudotiempo que los modelos continuos. Puede detectar diferencias entre días que un ajuste continuo no represente, aunque también puede captar diferencias de lote/estado no explicadas por pseudotiempo. Esta es una explicación de por qué pueden diferir las listas, no la validación biológica de sus exclusivos. La ejecución usa un solo gen a la vez y `nogroup=TRUE`: no corresponde atribuir esta exclusividad a agrupamiento multigénico o a particiones adaptativas que no se ejecutaron.

Tiene 91 exclusivos; 60 tienen q ≤ 0,01. Conserva 61/91 a media profundidad y 38/91 a un cuarto. Entre evaluables son 61/86 y 38/70. Los exclusivos spline de Mix conservan 16/70 y 2/70 (16/63 y 2/52 entre evaluables). Esta mayor estabilidad es descriptiva y deriva de los mismos datos; no es replicación independiente. Parte se explica por la mayor significación inicial: el q mediano de airpart es 0,000856, frente a 0,0284 en Mix spline. La sensibilidad estratificada por q se guarda en exclusive_depth_and_heldout.csv.

**E:** añade al spline tres interacciones entre estado y ejes de donante aprendidos de genes de otros cromosomas. El código de entrenamiento excluye el cromosoma del gen objetivo y utiliza los donantes de entrenamiento; los factores de donantes reservados se predicen usando expresión total. Su hipótesis ampliada permite detectar respuestas entre donantes que el componente fijo de A no representa.

Los 61 exclusivos tienen rango fijo 6 en E, frente a 3 en A. En 57/61 gana el componente fijo ampliado; en 60/61 su p fijo mejora frente a A. El componente heterogéneo es igual al de A en los 61. Esto da una explicación mecánica concreta de la diferencia entre pruebas; no demuestra que las interacciones sean biológicamente reales. E conserva 19/61 exclusivos a media profundidad y 8/61 a un cuarto. No hay exclusivos de E evaluables en los donantes reservados con el criterio actual: no puede afirmarse su replicación independiente.

Tampoco el tamaño de la lista absuelve a E: al seleccionar los 300 mejores genes por cada método, E y Mix spline tienen 18 exclusivos cada uno, frente a 0 de O y 8 de Mix lineal. Esto está registrado en el análisis previo de solapamiento.

## La diferencia más sólida: error simulado

Se remuestrearon conjuntamente 200 bloques de familia a través de los 48 escenarios mixtos y los cinco métodos (10.000 remuestreos, seed 20261116). Los intervalos se condicionan al diseño simulado guardado; no son intervalos para FDR genómico en Cuomo.

| Método | FDR medio | IC95% por bloques | Escenarios con estimación >5% | Escenarios con límite inferior puntual >5% |
|---|---:|---:|---:|---:|
| E | 3,83% | 3,58–4,09% | 8/48 | 1/48 |
| airpart | 4,85% | 4,56–5,14% | 23/48 | 2/48 |
| O | 4,20% | 3,95–4,45% | 5/48 | 2/48 |
| Mix lineal | 7,16% | 6,81–7,49% | 44/48 | 21/48 |
| Mix spline | 9,15% | 8,80–9,49% | 46/48 | 40/48 |

Las últimas cuentas son descriptivas, con intervalos por escenario sin corrección múltiple; los escenarios comparten bloques y no son 48 réplicas independientes. paired_fdr_simultaneous_differences.csv contiene las diferencias emparejadas con intervalos simultáneos para las diez comparaciones entre los cinco métodos.

El resultado no depende únicamente del generador propio: quitándolo, los FDR medios son E 3,88%, airpart 4,85%, Mix lineal 7,17% y Mix spline 9,20%.

**E y airpart no están exonerados.** En los cuatro mecanismos nulos de estrés, su error tipo I medio es 6,97% y 6,74%, respectivamente, frente a nominal 5%; O tiene 7,27%. Sus máximos de FDR por escenario son 14,13%, 8,95% y 12,14%. Los promedios agregados no prueban control universal.

## Hallazgo material: optimización de DAESC-Mix

El procedimiento principal conservaba los p-valores numéricos devueltos por DAESC, aunque las notas del ajuste completo o nulo no dijeran Converged. El código nativo puede detenerse con Update rejected cuando una actualización empeora la verosimilitud, o con Did not converge al agotar iteraciones. El adaptador usó los parámetros nativos: 200 iteraciones, dos actualizaciones Laplace y tres nodos; no se detectó un error de grados de libertad del spline (se usa ncol(X)−ncol(XNull)).

Recalculamos las mismas llamadas BH de las familias simuladas usando, como sensibilidad, p=1 cuando cualquiera de los dos ajustes no tenía nota Converged. Se conservaron los 13 rasgos en el denominador y las mismas verdades simuladas. No es un nuevo ajuste ni una solución inferencial validada.

| Variante | FDR original | FDR con ambos ajustes convergentes | Recall original | Recall con ambos ajustes convergentes |
|---|---:|---:|---:|---:|
| Mix lineal | 7,16% | 2,27% | 58,17% | 23,45% |
| Mix spline | 9,15% | 2,80% | 61,39% | 24,66% |

De los 2.024 falsos descubrimientos originales de Mix lineal, 1.399 (69,1%) no tenían ambos ajustes convergentes; en spline son 1.995/2.797 (71,3%). Estas proporciones usan el número de falsos descubrimientos, no el total de descubrimientos, y no equivalen al FDR medio de la figura. Solo el 37,3% y el 33,7% de todos los pares de ajustes simulados tenían ambas notas Converged. Esto debilita una explicación exclusivamente basada en la distribución asintótica del test: los problemas numéricos son parte material del rendimiento del procedimiento ejecutado. El filtro conservador también descarta muchos verdaderos descubrimientos y no demuestra que se haya reparado el método.

Entre los exclusivos reales de Mix lineal 13/18 tienen ambas notas Converged; en spline 42/70. Por ello no es correcto etiquetar los 70 exclusivos spline como fallos de optimización ni como falsos positivos. En la referencia Cuomo solo 25 están testados y 5 son positivos; los restantes desconocidos o no significativos no son negativos biológicos confirmados. E tiene 8 positivos entre 24 exclusivos testados, y airpart 6 entre 31: tampoco tienen validación completa.

El propio artículo de DAESC reconoce inflación de error tipo I de Mix en determinados escenarios y propone permutaciones para corregirla; tipo I y FDR son métricas distintas. Fuente primaria: https://www.nature.com/articles/s41467-023-42016-9 . La descripción general de airpart y sus contrastes por grupos está en https://academic.oup.com/bioinformatics/article/38/10/2773/6564225 ; la ejecución concreta se verifica en methods/novel/v3/baseline_native.R.

## Mensaje defendible

La exclusividad no es una prueba de falsedad. E y airpart tienen diferencias de hipótesis que ayudan a explicar sus listas; la mayor estabilidad de airpart aporta apoyo descriptivo. La crítica más fuerte a DAESC-Mix es el exceso de error y la alta frecuencia de ajustes sin convergencia exitosa bajo el procedimiento y los parámetros empleados. Exigir convergencia reduce ese exceso, pero también reduce mucho el recall. No se ha demostrado que DAESC-Mix, con otros parámetros, mejores ajustes o una calibración adicional, tenga necesariamente el mismo comportamiento.

English script:

“High exclusivity alone does not establish false positives. Airpart tests differences between collection days, while E includes additional donor–state interactions. The native DAESC-Mix workflow showed more systematic FDR inflation in our simulations, but much of that inflation involved fits without successful convergence flags; restricting to converged fits reduced FDR at a substantial cost in recall.”
