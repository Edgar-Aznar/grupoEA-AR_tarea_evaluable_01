import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold


def get_de_genes(results):
    """Devuelve los identificadores de genes que cumplen los criterios DE."""
    mask = (
        (results["padj"] < alpha) &
        (results["log2FoldChange"].abs() > lfc_threshold)
    )
    return set(results.loc[mask, "gene_id"])


# Leer los resultados de la cohorte completa
full = pd.read_csv(snakemake.input.full, sep="\t")

required = {"gene_id", "log2FoldChange", "padj"}
missing = required - set(full.columns)

if missing:
    raise ValueError(f"Faltan columnas en full: {sorted(missing)}")

if full["gene_id"].duplicated().any():
    raise ValueError("Hay identificadores de genes duplicados en full")

# La firma DE de la cohorte completa será nuestra referencia
F = get_de_genes(full)

print(f"Genes DE en full: {len(F)}")

rows = []

# Procesar cada una de las 20 submuestras
for path in snakemake.input.subsamples:

    subset_name = Path(path).parent.name
    n_text, seed_text = subset_name[1:].split("_s")
    n = int(n_text)
    seed = int(seed_text)

    sub = pd.read_csv(path, sep="\t")

    missing = required - set(sub.columns)
    if missing:
        raise ValueError(
            f"Faltan columnas en {subset_name}: {sorted(missing)}"
        )

    if sub["gene_id"].duplicated().any():
        raise ValueError(f"Genes duplicados en {subset_name}")

    # Conjunto de genes DE de la submuestra
    S = get_de_genes(sub)

    # Intersección y unión de las firmas
    intersection = S & F
    union = S | F

    # n_de: número de genes DE detectados
    n_de = len(S)

    # Sensibilidad: proporción de la firma full recuperada
    sensitivity = len(intersection) / len(F) if F else np.nan

    # FDP: proporción de genes de S que no están en F
    fdp = len(S - F) / len(S) if S else np.nan

    # Jaccard: similitud entre ambas firmas
    jaccard = len(intersection) / len(union) if union else np.nan

    # Spearman: correlación de los log2FC en genes evaluados en ambos
    common = full[["gene_id", "log2FoldChange"]].merge(
        sub[["gene_id", "log2FoldChange"]],
        on="gene_id",
        how="inner",
        suffixes=("_full", "_sub"),
        validate="one_to_one"
    )

    common = common.replace([np.inf, -np.inf], np.nan).dropna()

    if len(common) >= 2:
        spearman_lfc = common["log2FoldChange_full"].corr(
            common["log2FoldChange_sub"],
            method="spearman"
        )
    else:
        spearman_lfc = np.nan

    rows.append({
        "n": n,
        "seed": seed,
        "n_de": n_de,
        "sensitivity": sensitivity,
        "fdp": fdp,
        "jaccard": jaccard,
        "spearman_lfc": spearman_lfc
    })

    print(
        f"{subset_name}: n_de={n_de}, "
        f"sensitivity={sensitivity:.3f}, "
        f"fdp={fdp:.3f}, jaccard={jaccard:.3f}, "
        f"spearman={spearman_lfc:.3f}"
    )

# Crear tabla final
metrics = pd.DataFrame(rows).sort_values(["n", "seed"])

metrics.to_csv(
    snakemake.output[0],
    sep="\t",
    index=False,
    na_rep="NA"
)

print(f"\nSubmuestras procesadas: {len(metrics)}")
print(f"Tabla guardada en: {snakemake.output[0]}")
