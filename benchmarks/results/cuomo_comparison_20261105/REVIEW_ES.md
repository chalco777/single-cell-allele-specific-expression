# Lectura para la reunión: comparación de modelos de Cuomo

El trabajo SLURM1537121 terminó. No se volvieron a ajustar modelos ni a generar datos simulados. Las tres figuras PNG se revisaron visualmente: etiquetas, leyendas, ejes, notas y ausencia de recortes. Los PDF individuales conservan texto vectorial.

**No hay un ganador validado con los criterios actuales.** Sí hay líderes para tareas distintas:

- Concordancia con la referencia, seleccionando100 genes entre los mismos931 genes evaluables: J, scDALI linear y scDALI RBF recuperan78/100 genes publicados; B77, C76, A74, O73. Esta comparación no es una estimación de precisión verdadera. Los269 positivos publicados en ese universo derivan de ASE de la misma cohorte.
- Potencia descriptiva simulada, BH en familias de13 rasgos: O62,56%; DAESC-Mix spline61,39%; A58,82%. O supera al resto en el promedio simulado, con intervalos simultáneos entre los171 pares. Su ventaja sobre DAESC-Mix spline es1.17 puntos porcentuales; intervalo simultáneo95% [0.51, 1.83]. No alcanza los5 puntos exigidos en el protocolo.
- Control del error: ninguno aprueba54/54 escenarios. M aprueba52/54; H score v1 y J51/54; O30/54. Pasar más escenarios es descriptivo: no sustituye aprobar el gate ni demuestra que un método sea universalmente mejor. La confirmación más amplia de H sigue marcada incomplete.

Una ventaja de potencia sin calibración puede deberse en parte a más falsos positivos. Por eso no recomendamos declarar a O ganador. Tampoco basta que J/scDALI encabecen el top100 de referencia: son diferencias pequeñas en una referencia parcial y no independiente, y el orden cambia según el tamaño seleccionado.

## Qué permiten decidir los resultados existentes

Son suficientes para cuantificar concordancia, sensibilidad y diferencias de potencia bajo el diseño simulado, y para concluir que todavía no se cumplen los requisitos registrados de superioridad. No basta descargar una referencia para convertirlos en una prueba de exactitud en datos reales. Para una afirmación más fuerte, queda identificar y resolver las causas de los fallos de calibración y confirmar cualquier revisión en simulaciones nuevas separadas de desarrollo, además de evidencia biológica independiente. Eso requeriría un trabajo posterior; no se cambió ningún modelo ni umbral en esta comparación.

## Archivos

1. `01_reference_agreement.png` / `.pdf`: comparar coincidencias a igual número de genes, referencia principal y sensibilidad.
2. `02_calibration_and_power.png` / `.pdf`: distinguir control del error de capacidad de detectar efectos.
3. `03_paired_power_differences.png` / `.pdf`: magnitud e incertidumbre de la ventaja descriptiva de O.

`REPORT_ES.md` tiene el detalle; `decision.json` la conclusión; `manifest.json` las fuentes y parámetros. La inferencia bootstrap es condicional a los generadores guardados, no una garantía exacta o universal. Los5 subconjuntos y la métrica ajustada son sensibilidades, no confirmaciones independientes; los intervalos corrigen los171 pares dentro de cada métrica/subconjunto.
