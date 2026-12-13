import sys

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Todo lo que imprima el script, errores incluidos, va al fichero de log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# Parámetros de la regla
condition = snakemake.params.condition_column
covariates = snakemake.params.covariates
test = snakemake.params.test
reference = snakemake.params.reference
min_count = snakemake.params.min_count
alpha = snakemake.params.alpha

# Leer la tabla de muestras de este subset y la matriz de conteos
samples = pd.read_csv(snakemake.input.samples, sep="\t", index_col=0)
counts = pd.read_csv(snakemake.input.counts, index_col=0)

# Quedarse solo con las muestras de este subset, en el mismo orden que samples
faltan = set(samples.index) - set(counts.columns)
if faltan:
    raise ValueError(f"Muestras de samples.tsv sin conteos: {sorted(faltan)}")
counts = counts[list(samples.index)]
print(f"Subset con {counts.shape[1]} muestras y {counts.shape[0]} genes antes del filtro")


# Filtro de genes poco expresados, recalculado para este subset:
# se queda un gen si tiene >= min_count lecturas en al menos tantas
# muestras como tenga el grupo más pequeño del subset
min_samples = samples[condition].value_counts().min()
muestras_ok = (counts >= min_count).sum(axis=1)
keep = muestras_ok >= min_samples
counts = counts[keep]
print(f"Filtro: >= {min_count} lecturas en >= {min_samples} muestras; quedan {counts.shape[0]} genes")


# DESeq2: diseño con las covariables y la condición de interés al final
# Quitar del diseño las covariables con un solo valor en este subset:
# si todas las muestras son de la misma placa, no hay nada que corregir
used_covariates = []
for cov in covariates:
    if samples[cov].nunique() > 1:
        used_covariates.append(cov)
    else:
        print(f"Covariable '{cov}' con un solo valor en este subset; se quita del diseño")

design = "~ " + " + ".join(used_covariates + [condition])
print(f"Diseño: {design}")

dds = DeseqDataSet(
    counts=counts.T,
    metadata=samples,
    design=design,
    n_cpus=snakemake.threads,
)
dds.deseq2()

# Test: tumor frente a normal
stats = DeseqStats(
    dds,
    contrast=[condition, test, reference],
    alpha=alpha,
    n_cpus=snakemake.threads,
)
stats.summary()

# Guardar los resultados de todos los genes
results = stats.results_df
results.index.name = "gene_id"
results.to_csv(snakemake.output[0], sep="\t")