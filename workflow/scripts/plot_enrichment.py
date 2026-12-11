import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha

# Leer resultados del enriquecimiento
df = pd.read_csv(snakemake.input[0], sep="\t")

required = {"Term", "Adjusted P-value"}
missing = required - set(df.columns)

if missing:
    raise ValueError(f"Faltan columnas: {sorted(missing)}")

# Convertir los valores ajustados a formato numérico
df["Adjusted P-value"] = pd.to_numeric(
    df["Adjusted P-value"], errors="coerce"
)

# Seleccionar términos significativos
significant = df.loc[
    df["Adjusted P-value"] < alpha
].copy()

# Seleccionar los diez términos más significativos
top = significant.sort_values(
    "Adjusted P-value"
).head(10).copy()

subset = snakemake.wildcards.subset
library = snakemake.wildcards.library
direction = snakemake.wildcards.direction

fig, ax = plt.subplots(figsize=(11, 6))

if top.empty:
    ax.text(
        0.5, 0.5,
        "No hay términos significativamente enriquecidos",
        ha="center",
        va="center",
        transform=ax.transAxes,
    )
    ax.set_axis_off()

else:
    # Evitar logaritmos de cero
    pvalues = top["Adjusted P-value"].clip(
        lower=np.finfo(float).tiny
    )

    scores = -np.log10(pvalues)

    ax.barh(top["Term"], scores)
    ax.invert_yaxis()

    ax.set_xlabel("-log10(Adjusted P-value)")
    ax.set_ylabel("Término biológico")
    ax.grid(axis="x", alpha=0.25)

    ax.set_title(
        f"Enriquecimiento: {subset} | {library} | {direction}"
    )

fig.tight_layout()
fig.savefig(snakemake.output[0], dpi=300, bbox_inches="tight")
plt.close(fig)

print(f"Términos significativos: {len(significant)}")
print(f"Términos representados: {len(top)}")
print(f"Figura generada: {snakemake.output[0]}")
