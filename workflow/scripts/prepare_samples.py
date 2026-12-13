import sys

import pandas as pd

# Todo lo que imprima el script, errores incluidos, va al fichero de log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# Parámetros de la regla, con nombres cortos
condition = snakemake.params.condition_column
covariates = snakemake.params.covariates
test = snakemake.params.test
reference = snakemake.params.reference

# Leer los datos
metadata = pd.read_csv(snakemake.input.metadata, index_col=0)
count_samples = pd.read_csv(snakemake.input.counts, index_col=0, nrows=0).columns


# Comprobaciones: si algo no cuadra, parar con un mensaje claro

# 1. La columna de condición existe en metadata
if condition not in metadata.columns:
    raise ValueError(f"La columna '{condition}' no está en metadata")

# 2. Toda muestra de counts necesita su fila en metadata
sin_metadata = set(count_samples) - set(metadata.index)
if sin_metadata:
    raise ValueError(f"Muestras de counts sin metadata: {sorted(sin_metadata)}")

# 3. Las muestras de metadata sin conteos se descartan, avisando en el log
sobran = set(metadata.index) - set(count_samples)
if sobran:
    print(f"Se descartan {len(sobran)} muestras de metadata sin conteos: {sorted(sobran)}")

# 4. Los niveles del config existen en la columna de condición
if test not in metadata[condition].unique():
    raise ValueError(f"El nivel test '{test}' no está en la columna '{condition}'")
if reference not in metadata[condition].unique():
    raise ValueError(f"El nivel reference '{reference}' no está en la columna '{condition}'")


# Tabla de salida: una fila por muestra de counts, columnas condición + covariables
samples = metadata.loc[list(count_samples), [condition] + covariates]
samples.index.name = "sample"
samples.to_csv(snakemake.output[0], sep="\t")

# Resumen en el log: cuántas muestras hay de cada grupo
print(samples[condition].value_counts())