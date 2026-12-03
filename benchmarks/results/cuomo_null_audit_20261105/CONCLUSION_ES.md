# ¿Hay que rehacer la calibración?

**No hace falta repetir todas las simulaciones para la rotación. Sí había que corregir la descripción de diversidad y el análisis de incertidumbre.** Trabajo1537167 completado usando resultados guardados, sin nuevas simulaciones ni ajustes. Las seis figuras se regeneraron con la revisión correcta y se revisaron visualmente.

## Qué cambia la crítica

- El error tipo I tiene cinco mecanismos nulos por tres profundidades. Trece nombres reutilizan el básico; H y variance_only comparten el de precisión dinámica. Sus realizaciones añaden precisión, no trece mecanismos nuevos.
- Hay dieciséis generadores con alternativas. variance_only y capture_confounded son escenarios totalmente nulos.
- El FDR sí depende de las alternativas, porque su denominador es el número total de descubrimientos. Por eso conservamos54 escenarios completos para FDR; no lo reducimos a cinco leyes.
- Los escenarios comparten metadatos y entrenamiento por índice de familia. La incertidumbre ahora remuestrea esos200 bloques conjuntamente, manteniendo el emparejamiento entre los19 métodos. No contamos9600 escenario-familias como9600 réplicas conjuntas independientes.
- La validez de permutar depende de la intercambiabilidad/invariancia del procedimiento completo. Efecto cero no basta para afirmar exactitud. El nulo básico es una comprobación necesaria y útil, no una demostración de robustez amplia.

## Evidencia actual

Para H_score_v1, la validación con conteos frescos seed20261104 da error tipo I medio4,59% en el mecanismo básico (IC95% de bloques4,44–4,74%) y4,42% en estrés (4,16–4,67%), frente a nominal5%. No hay nulos ausentes ni inválidos en estos54 escenarios comparables. La marca histórica incomplete correspondía a un plan de132 estratos; no describe estos54 conservados. Esta H es `H-dynamic-dispersion-cluster-score-v1`, dentro de generaciónv3, hash864e5fa947a721a34b3431f4ddd13288ba107fad1e6d1ddb39d1e117ef9fb377. La H legacy no se usó.

Esto respalda una calibración algo conservadora de H en los mecanismos probados. No demuestra que sea el mejor modelo: tiene menor potencia en estos experimentos. Su referencia fresca usa conteos distintos, pero no es una nueva cohorte ni un entrenamiento completamente independiente.

El FDR familiar observado de H en esa confirmación fresca tiene media0,97% y máximo2,08% entre los54 escenarios, a BH nominal5%. Son estimaciones por escenario bajo familias de13 rasgos; no certifican FDR genómico ni un límite universal exacto.

O conserva la mayor potencia BH media (62,56%), pero su error tipo I pasa de5,02% en básico a7,27% en estrés. Las diferencias de potencia son interpretables junto con esas tasas: no todo aumento de detección es un aumento de aciertos a igual error. La ventaja de O frente a DAESC-Mix spline sigue siendo1,17 puntos porcentuales; intervalo simultáneo actualizado aproximadamente0,50–1,84 puntos, condicionado al diseño guardado.

La comparación real con la referencia mantiene J/scDALI linear/scDALI RBF78/100 en el top100, pero usa ASE de la misma cohorte y scDALI sin orientación reguladora: corroboración parcial, no una medida independiente de exactitud.

## Alcance suficiente para la rotación

Presentar tasas de error y potencia por mecanismos/profundidad, sus intervalos, fallos de ajuste, sensibilidad al error efectivo y concordancia con evidencia publicada. Esto permite conclusiones acotadas y defendibles sin exigir que todos pasen todo.

No hace falta sustituir los datos existentes por repetir otra vez los mismos nulos. Una ampliación futura solo se justifica si se quiere afirmar robustez a algo no probado: dependencia residual entre células, otros números de donantes, coberturas desequilibradas o mayores desajustes de modelo. Tal ampliación tendría que fijar su objetivo antes de ver resultados; no se necesita para rescatar la utilidad de la comparación actual.

Las seis páginas actualizadas están en `figures/cuomo_20261105/Cuomo_six_figures_H_score_v1.pdf`. Valores y procedencia están en las tablas CSV y manifest.json de esta carpeta. Las tablas/decisiones anteriores se conservan como históricas; las nuevas tasas agrupadas y los intervalos por bloques conjuntos son la interpretación vigente.
