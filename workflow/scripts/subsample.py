import sys

import pandas as pd

# Todo lo que imprima el script, errores incluidos, va al fichero de log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# Parámetros de la regla
condition = snakemake.params.condition_column
test = snakemake.params.test
reference = snakemake.params.reference
match_by = snakemake.params.match_by

# Comodines: llegan como texto, se pasan a número
n = int(snakemake.wildcards.n)
seed = int(snakemake.wildcards.seed)

# Leer las 75 muestras validadas y separarlas por grupo
samples = pd.read_csv(snakemake.input[0], sep="\t", index_col=0)
normals = samples[samples[condition] == reference]
tumors = samples[samples[condition] == test]

# n no puede superar el tamaño de ningún grupo
if n > len(normals) or n > len(tumors):
    raise ValueError(f"n = {n} supera el tamaño de algún grupo: {len(tumors)} {test}, {len(normals)} {reference}")
print(f"Submuestra n{n}_s{seed}: {n} {test} y {n} {reference}, elegidas con semilla {seed}")

# Elegir los normales al azar, con la semilla
chosen_normals = normals.sample(n=n, random_state=seed)

# Elegir los tumorales: sin emparejar, o con los mismos por placa que los normales
if match_by is None:
    chosen_tumors = tumors.sample(n=n, random_state=seed)
else:
    per_level = chosen_normals[match_by].value_counts().sort_index()
    pieces = []
    for level, count in per_level.items():
        candidates = tumors[tumors[match_by] == level]
        if count > len(candidates):
            raise ValueError(f"{match_by} = {level}: hacen falta {count} {test} y solo hay {len(candidates)}")
        pieces.append(candidates.sample(n=count, random_state=seed))
    chosen_tumors = pd.concat(pieces)

subset = pd.concat([chosen_tumors, chosen_normals])

# Comprobación final: n muestras de cada grupo y ninguna repetida
if (subset[condition] == test).sum() != n or (subset[condition] == reference).sum() != n:
    raise ValueError(f"La submuestra no tiene {n} muestras de cada grupo")
if subset.index.duplicated().any():
    raise ValueError("Hay muestras repetidas en la submuestra")

subset.to_csv(snakemake.output[0], sep="\t")

# Resumen en el log
if match_by is None:
    print(subset[condition].value_counts())
else:
    print(pd.crosstab(subset[condition], subset[match_by]))