import sys

import pandas as pd
import gseapy as gp

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold
library = snakemake.params.gene_set
direction = snakemake.wildcards.direction

# Leer resultados DESeq2 del subconjunto correspondiente
res = pd.read_csv(snakemake.input[0], sep="\t")

# Comprobar columnas necesarias
required = {"gene_id", "log2FoldChange", "padj"}
missing = required - set(res.columns)

if missing:
    raise ValueError(f"Faltan columnas: {sorted(missing)}")

# Fondo: todos los genes que han superado el filtro de expresión
background = (
    res["gene_id"]
    .dropna()
    .astype(str)
    .str.strip()
    .unique()
    .tolist()
)

# Seleccionar genes DE según la dirección
if direction == "up":
    mask = (
        (res["padj"] < alpha) &
        (res["log2FoldChange"] > lfc_threshold)
    )
elif direction == "down":
    mask = (
        (res["padj"] < alpha) &
        (res["log2FoldChange"] < -lfc_threshold)
    )
else:
    raise ValueError(f"Dirección desconocida: {direction}")

genes = (
    res.loc[mask, "gene_id"]
    .dropna()
    .astype(str)
    .str.strip()
    .unique()
    .tolist()
)

print(f"Biblioteca: {library}")
print(f"Dirección: {direction}")
print(f"Genes del fondo: {len(background)}")
print(f"Genes enviados a Enrichr: {len(genes)}")

# Columnas esperadas para la tabla de resultados
columns = [
    "Gene_set",
    "Term",
    "P-value",
    "Adjusted P-value",
    "Old P-value",
    "Old Adjusted P-value",
    "Odds Ratio",
    "Combined Score",
    "Genes",
]

# Si no hay genes de esa dirección, guardar una tabla vacía.
# No es un error: significa que no se cumple el criterio DE.
if not genes:
    enriched = pd.DataFrame(columns=columns)
    print("No hay genes para realizar el enriquecimiento.")

else:
    result = gp.enrichr(
        gene_list=genes,
        gene_sets=library,
        organism="human",
        background=background,
        outdir=None,
        no_plot=True,
        verbose=True,
    )

    enriched = result.results

    if enriched is None:
        enriched = pd.DataFrame(columns=columns)

    if not enriched.empty:
        enriched = enriched.sort_values("Adjusted P-value")

# Guardar los resultados
enriched.to_csv(snakemake.output[0], sep="\t", index=False)

print(f"Resultados de enriquecimiento: {len(enriched)}")
print(f"Archivo generado: {snakemake.output[0]}")
