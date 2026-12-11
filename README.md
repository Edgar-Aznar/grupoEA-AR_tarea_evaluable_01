# Tarea evaluable 01 · Grupo EA-AR

Análisis de expresión diferencial tumor frente a normal (TCGA-BRCA) con PyDESeq2,
convertido en un flujo de Snakemake, con un estudio de estabilidad por submuestreo.

## Grupo

| Miembro | Cuenta de GitHub |
|---|---|
| Edgar Aznar | `Edgar-Aznar` |
| Alejandro Román Ruiz | `AleRomanRuiz` |

## Lenguaje y herramientas

Todo el flujo está en **Python 3.12**:

- Snakemake ≥ 9 para el flujo (entorno `environment.yml`).
- PyDESeq2 0.5.4 para la expresión diferencial, gseapy 1.3.2 para el enriquecimiento
  con Enrichr, y pandas y matplotlib para las tablas y las figuras (entorno
  `workflow/envs/python.yaml`, que Snakemake crea automáticamente).

## Datos

Los datos son los de la Tarea 02 (aula virtual) y **no están en el repositorio**.
Antes de ejecutar, cread la carpeta con `mkdir -p data/raw` y copiad en ella los
dos ficheros:

```
data/raw/counts.csv.gz     # conteos crudos: 20502 genes × 75 muestras
data/raw/metadata.csv.gz   # columnas site y plate
```

## Ejecución

Desde la raíz del proyecto:

```bash
conda env create -p ./.venv -f environment.yml
conda activate ./.venv
snakemake --profile workflow/profiles/default -n  # dry-run
snakemake --profile workflow/profiles/default  # ejecutar
mkdir -p results
snakemake --profile workflow/profiles/default --rulegraph | dot -Tpng -o results/rulegraph.png
snakemake --profile workflow/profiles/default --lint
```

El perfil `workflow/profiles/default` activa Conda y usa 4 núcleos. La primera
ejecución tarda más porque Snakemake crea el entorno de las reglas. Después, el
flujo completo (21 análisis de DESeq2) tarda unos 15-20 minutos en un portátil.

Los parámetros (diseño, umbrales, tamaños y semillas del submuestreo, librerías de
enriquecimiento) están en `config/config.yaml`.

## Resultados

Las tablas, figuras de análisis, logs y benchmarks se generan al ejecutar el flujo y no se versionan. La excepción es `results/rulegraph.png`, que se incluye en el repositorio.

| Ruta | Contenido |
|---|---|
| `results/full/samples.tsv` | Muestras de la cohorte completa (75), con su grupo y su placa |
| `results/full/deseq2_all_results.tsv` | Resultados de DESeq2 de todos los genes que pasan el filtro |
| `results/full/deseq2_de_genes.tsv` | Genes DE (padj < α y \|log2FC\| > lfc_threshold) |
| `results/full/volcano.png`, `results/full/ma.png` | Volcano plot y MA plot |
| `results/full/top10_up_genes.tsv`, `results/full/top10_down_genes.tsv` | Top 10 genes sobreexpresados y reprimidos, ordenados por padj |
| `results/full/top10_genes.png` | Gráfico de barras comparativo de los 20 genes seleccionados |
| `results/n{n}_s{seed}/samples.tsv` | Muestras de cada submuestra (n tumorales + n normales, semilla seed) |
| `results/n{n}_s{seed}/deseq2_all_results.tsv` | Resultados de DESeq2 de cada submuestra |
| `results/summary/n_de.tsv` | Número de genes DE de cada submuestra |
| `results/summary/metrics.tsv` | Métricas de cada submuestra frente a la cohorte completa |
| `results/summary/benchmark.tsv`, `results/summary/benchmark.png` | Tiempo real y de CPU de DESeq2 frente a n |
| `results/rulegraph.png` | Grafo de reglas del flujo |
| `logs/` | Un log por regla y subset |
| `benchmarks/` | Medición de tiempo y memoria de cada ejecución de DESeq2 |
| `results/{subset}/enrichment/{library}_{direction}.tsv` | Resultados de enriquecimiento GO BP y Reactome para genes up y down, en `full` y `n3_s1` |
| `results/{subset}/enrichment/{library}_{direction}.png` | Gráficos de barras con los 10 términos más significativos (Adjusted P-value < 0,05) |
| `results/summary/metrics.png` | Gráficas de las métricas frente al tamaño de submuestra, con media ± desviación típica entre semillas |

## Decisiones de diseño

- **Muestras:** `metadata.csv.gz` incluye una muestra (`fake-tcga-sample-000`) que no
  está en la matriz de conteos; se descarta y queda registrada en
  `logs/full/prepare_full.log`. Si una muestra de la matriz de conteos no tuviera
  metadatos, el flujo se detiene con un error.
- **Filtro de genes:** se conservan los genes con al menos `min_count` lecturas (10)
  en al menos tantas muestras como tenga el grupo más pequeño del subset: 20 en la
  cohorte completa y n en cada submuestra. El filtro se calcula de nuevo en cada
  submuestra, dentro de la regla de DESeq2, con sus propias muestras.
- **Placa en las submuestras:** con `match_by: "plate"` (`config.yaml`), se eligen al
  azar n muestras normales con la semilla y, después, el mismo número de tumorales
  de cada placa. Así cada placa tiene tantos tumores como normales, la placa no se
  confunde con el grupo y el diseño `~ plate + site` siempre se puede estimar. Si una
  submuestra tuviera una sola placa, la covariable se quita del diseño y se indica en
  su log. Con `match_by: null` el muestreo es aleatorio simple, sin emparejar.
- **Genes DE:** un gen es DE si `padj < alpha` y `|log2FoldChange| > lfc_threshold`
  (0,05 y 1 en `config.yaml`). El contraste es `Primary_Solid_Tumor` frente a
  `Solid_Tissue_Normal`, así que un log2FC positivo indica más expresión en el tumor.
  Todas las reglas usan esta misma definición.

## Contribuciones

### Alejandro Román Ruiz

- Estructura del proyecto: `.gitignore`, `environment.yml`, `config/config.yaml`,
  estructura de `workflow/` (perfil, entorno de las reglas, `common.smk`) y rama
  `develop` (PR #2).
- Bloque A: regla `prepare_full` (tabla de muestras y comprobaciones) y regla
  `deseq2` con el comodín `{subset}` y el filtro recalculado por subset (PR #3).
- Bloque C: regla `subsample` con emparejamiento por placa configurable,
  restricciones de comodines, DESeq2 sobre las 20 submuestras y regla de
  agregación `n_de` (PR #4).
- Bloque D: directiva `benchmark:` en la regla de DESeq2 y figura del tiempo real y
  de CPU frente a n (PR #6).
- README.

### Edgar Aznar

- Bloque A: exportación de genes diferencialmente expresados, figuras volcano y MA, y selección y representación del Top 10 de genes up y down.
- Bloque B: regla general de enriquecimiento con GSEApy y Enrichr, separación de genes up/down y uso de los genes filtrados como background. Generación de las figuras de enriquecimiento y del grafo de reglas.
- Bloque D: cálculo de las métricas de estabilidad entre submuestras y generación de la figura comparativa de métricas.
