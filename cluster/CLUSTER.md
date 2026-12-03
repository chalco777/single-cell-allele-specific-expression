# Continuación completa en Skyriver

Verificado por SSH el 30 de octubre de 2026: login `leia1`, Linux x86_64,
SLURM accesible con shell de login, módulo `anaconda3/3.11`, partición `defq15`
activa, máximo 4 días por job, nodos de 48 CPUs y 230000 MB. Cuenta por
defecto `liuzlab`, QoS por defecto `liuzlab_qos`, permitida en defq15. Existe
`~/sc2_project` con una transferencia incompleta anterior. Usar una carpeta nueva.

El archivo nuevo contiene datos crudos, todo el procesamiento, expresión/PCA/UMAP,
sensibilidades, figuras, artículos, protocolos, código, logs y checkpoints.
Se excluyen entornos/binarios de macOS, cachés de instalación y archivos .tmp.
Los entornos se reconstruyen en Linux; `environment.yml` es un registro histórico
macOS y NO se usa para instalar Linux. Las versiones de los paquetes principales
se tomaron de los entornos locales funcionales; Jupyter se agrega sin versión fija.
No hay que descargar Cuomo ni repetir el procesamiento.

## 1. Mac: crear el snapshot y transferir

Si el archivo ya está preparado, empieza en `ssh ... mkdir`. Para un snapshot más
reciente usa otro nombre con `--output` y cambia ese nombre en los comandos.
El empaquetador no reemplaza archivos existentes. Solo incluye filas JSONL
completas y checkpoints RDS confirmados mediante rename atómico. Los procesos
locales pueden continuar; cualquier avance posterior queda fuera del snapshot.

```bash
cd /Users/adrianchalco/Documents/sc2_project
.envs/ase-novel/bin/python cluster/make_bundle.py
ssh skyriver 'mkdir ~/sc2_project_20261030_full'
rsync -avP sc2_skyriver_full.tar.gz sc2_skyriver_full.tar.gz.sha256 skyriver:~/sc2_project_20261030_full/
ssh -t skyriver 'bash -l'
```

No mezclar resultados locales posteriores con los JSONL del cluster: duplicaría
filas. Tampoco extraer otro snapshot sobre una continuación ya iniciada.

## 2. Skyriver: extraer y comprobar

```bash
cd ~/sc2_project_20261030_full
sha256sum -c sc2_skyriver_full.tar.gz.sha256
tar -xzf sc2_skyriver_full.tar.gz
module load anaconda3/3.11
python cluster/verify_bundle.py
mkdir -p logs
```

La comprobación compara tamaño y SHA256 de todos los archivos extraídos y muestra
el inventario exacto del snapshot. Puede tardar al leer los ~13 GB de datos.

## 3. Instalar y comprobar en un nodo de cómputo

```bash
setup_job=$(sbatch --parsable cluster/setup.slurm)
setup_job=${setup_job%%;*}
echo "$setup_job"
squeue -u "$USER"
```

`setup.slurm` solicita 4 CPUs, 32 GB, 8 horas. Usa el solver libmamba. Instala Python 3.12 + R 4.6 en
`.envs/cluster-main`, Python 3.9 en `.envs/cluster-scdali`, paquetes R en
`.r-library-cluster` y compila chi2comb desde la fuente incluida, sin sudo.
Se eliminó la combinación Conda `chi2comb chiscore` que ya había fallado localmente.
Ejecuta pruebas v1/v2 y scDALI, auditoría completa de inputs y un gen con los
cinco métodos. Conserva exports de paquetes Linux y sessionInfo de R.
Los paquetes adicionales de R se compilan desde CRAN/Bioconductor: sus builds
Conda todavía requieren R 4.4/4.5 y bloquearon el setup original 1533186.
La reparación final 1533203 terminó COMPLETED 0:0 y novel 1533187 ya está
en ejecución. Los jobs auxiliares 1533201/1533202 repararon zlib y CMake/NLopt.
No reenviar la cadena en la carpeta activa.

Necesita acceso a conda-forge, CRAN, PyPI, el repositorio CPU de PyTorch y Bioconductor
desde el nodo. La instalación Linux todavía debe pasar estas verificaciones.

```bash
tail -f logs/setup-${setup_job}.txt
# Ctrl-C solo cierra tail.
sacct -j "$setup_job" --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS
```

## 4. Continuar ajustes pendientes

Los cuatro análisis primarios se ejecutan en paralelo, con 10 workers y 64 GB
por job: total 40 CPUs y 256 GB, dentro de los límites de la guía de Skyriver
(144 CPUs y 690 GB por usuario). El límite total de 10 workers era local al Mac. Cada ajuste tiene hasta 95 horas, dentro del máximo de defq15.
Los jobs R continúan al universo completo de 2707 genes, reutilizando los
checkpoints del subconjunto common500. Esto amplía la ejecución local del
subconjunto, sin cambiar filtros, modelo, semillas ni resultados guardados.
No interpretar el número de archivos common500 como haber completado los 2707.
No se repite scDALI real: ya se intentaron los 2707 genes, incluyendo un error
registrado que se conserva. Los runners también preservan fallos/ajustes inválidos.

Ejecutar en la misma shell que conserva `setup_job` (o asignarle el ID impreso):

```bash
novel_job=$(sbatch --parsable --dependency=afterok:$setup_job cluster/run.slurm novel)
novel_job=${novel_job%%;*}
airpart_job=$(sbatch --parsable --dependency=afterok:$setup_job cluster/run.slurm airpart)
airpart_job=${airpart_job%%;*}
bb_job=$(sbatch --parsable --dependency=afterok:$setup_job cluster/run.slurm daesc_bb)
bb_job=${bb_job%%;*}
mix_job=$(sbatch --parsable --dependency=afterok:$setup_job cluster/run.slurm daesc_mix)
mix_job=${mix_job%%;*}
calibration_job=$(sbatch --parsable --dependency=afterok:$novel_job:$airpart_job:$bb_job:$mix_job cluster/run.slurm calibration)
calibration_job=${calibration_job%%;*}
sim_job=$(sbatch --parsable --dependency=afterok:$calibration_job cluster/simulation_baselines.slurm)
sim_job=${sim_job%%;*}
sens_job=$(sbatch --parsable --dependency=afterok:$sim_job cluster/sensitivity.slurm)
sens_job=${sens_job%%;*}
ablation_job=$(sbatch --parsable --dependency=afterok:$sens_job cluster/run.slurm novel_bb_ablation)
ablation_job=${ablation_job%%;*}
printf '%s\n' "setup=$setup_job" "novel=$novel_job" "airpart=$airpart_job" "bb=$bb_job" "mix=$mix_job" "calibration=$calibration_job" "simulation_baselines=$sim_job" "sensitivity=$sens_job" "ablation=$ablation_job" | tee logs/submitted-jobs.txt
squeue -u "$USER"
```

`calibration` reutiliza los 7800 ajustes y materializa los CSV; no vuelve a
ajustar filas guardadas. La matriz de baselines usa 12 tareas (3 coberturas ×
4 métodos), una a la vez. Sensibilidad usa 20 tareas (training, heldout,
reads_half, reads_quarter × los mismos 5 métodos reales), una a la vez.
La ablation real se calcula en su archivo separado.

Salidas principales: `benchmarks/results/cuomo_day0_day3/all/`;
simulaciones: `simulations/results/v2_calibration_stable/coverage_*/baselines/`;
sensibilidad: `benchmarks/results/cuomo_sensitivity/`.

## 5. Inspección, reanudación y retorno

```bash
squeue -u "$USER" -o '%.18i %.12j %.10T %.12M %.35R'
sacct -S 2026-10-30 --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python scripts/audit_cuomo_resume.py --output logs/cluster-final-audit.json
```

`afterok` detiene los pasos dependientes ante un fallo de proceso. Un exit 0 de
los runners no garantiza resultados estadísticos válidos: mantienen los errores
por gen como parte de los resultados. Revisar CSV/logs y la auditoría. La auditoría
incluye calibración v2 e inputs, no reemplaza una comparación final de métodos.
Si un job llega al límite temporal, esperar que termine y volver a enviar el
mismo comando: se conservan las filas JSONL y los RDS por gen. Luego actualizar
la dependencia del siguiente job con el ID nuevo:

```bash
# Ejemplo: reemplazar los IDs por los de la cadena que falló.
# replacement=$(sbatch --parsable cluster/run.slurm daesc_mix)
# scontrol update JobId=ID_SIGUIENTE Dependency=afterok:${replacement%%;*}
```

No ejecutar simultáneamente dos jobs del mismo método y mismo directorio de
salida. Para reanudar una tarea de array fallida, reenviar solo su índice con
`sbatch --array=INDICE cluster/simulation_baselines.slurm` o `cluster/sensitivity.slurm`.
El resto de las tareas independientes no necesita repetirse.

Desde otra terminal en el Mac, descargar la continuación a otra carpeta:

```bash
cd /Users/adrianchalco/Documents/sc2_project
mkdir -p skyriver_results_20261030
rsync -avP skyriver:~/sc2_project_20261030_full/benchmarks/results/ skyriver_results_20261030/benchmarks/
rsync -avP skyriver:~/sc2_project_20261030_full/simulations/results/ skyriver_results_20261030/simulations/
rsync -avP skyriver:~/sc2_project_20261030_full/logs/ skyriver_results_20261030/logs/
rsync -avP skyriver:~/sc2_project_20261030_full/cluster/ skyriver_results_20261030/cluster/
```

## Alcance científico

La calibración completa v2 tiene rechazos nulos 110/2000, 106/2000, 78/2000
para coberturas 3/10/30. Límites Wilson 95% superiores: 0.065871, 0.063703,
0.048406. Cobertura 3 NO pasa el umbral preespecificado de 0.065.
No cambiar ese umbral ni afirmar superioridad por terminar estos jobs.
El heldout estricto tiene solo 14 genes elegibles. Continúa siendo un estudio
Cuomo; no equivale a validación en dos datasets independientes.

El informe final de comparación, las figuras finales y cualquier v3 requieren
trabajo posterior. No ejecutar `scripts/resume_cuomo.py` en Linux: conserva las
rutas del Mac y referencia `benchmarks.summarize_cuomo`, que todavía no existe.
Los scripts SLURM de esta guía no utilizan ese controlador ni ese módulo.

El archivo sc2_skyriver_full.tar.gz conserva el instalador original como snapshot.
Si vuelves a extraerlo en otra carpeta, transfiere después los scripts corregidos
cluster/setup.sh y cluster/install_R.R antes de enviar el setup. No extraigas
el snapshot sobre la ejecución actual.

## Recuperación verificada en Skyriver

Setup 1533203 completado 0:0. Pasaron 12 tests v1, 5 tests v2, 2 tests scDALI,
el test C de chi2comb, auditoría de inputs y un gen con cada método. Novel
1533187 está RUNNING y avanzó de 932 a 1066 filas guardadas al comprobarlo.
Los jobs 1533188–1533194 esperan en la cadena original. No volver a enviarlos.
El instalador actualizado incluye zlib, CMake y NLopt. El archivo tar conserva
el instalador histórico: usar los scripts corregidos en una nueva instalación.

## Ejecución primaria en paralelo

1533187 (v2), 1533188 (Airpart), 1533189 (DAESC-BB) y 1533190 (DAESC-Mix)
están RUNNING simultáneamente a petición del usuario. Calibración 1533191
espera afterok los cuatro. Las siguientes etapas conservan sus dependencias.
No volver a enviar estos jobs.
