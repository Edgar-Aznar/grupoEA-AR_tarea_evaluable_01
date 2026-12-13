import sys

import pandas as pd
import matplotlib.pyplot as plt

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold

# Leer resultados completos de DESeq2
res = pd.read_csv(snakemake.input[0], sep="\t")

# Comprobar columnas necesarias
required = {"gene_id", "log2FoldChange", "padj"}
missing = required - set(res.columns)

if missing:
    raise ValueError(f"Faltan columnas: {sorted(missing)}")

# Eliminar valores no válidos
res["log2FoldChange"] = pd.to_numeric(
    res["log2FoldChange"], errors="coerce"
)
res["padj"] = pd.to_numeric(res["padj"], errors="coerce")

res = res.dropna(subset=["gene_id", "log2FoldChange", "padj"])

# Seleccionar genes diferencialmente expresados
de = res.loc[
    (res["padj"] < alpha) &
    (res["log2FoldChange"].abs() > lfc_threshold)
].copy()

# Separar genes sobreexpresados y reprimidos
up = de.loc[de["log2FoldChange"] > lfc_threshold].copy()
down = de.loc[de["log2FoldChange"] < -lfc_threshold].copy()

# Ordenar por significación ajustada y seleccionar los diez primeros
top_up = up.sort_values(
    ["padj", "gene_id"]
).head(10).copy()

top_down = down.sort_values(
    ["padj", "gene_id"]
).head(10).copy()

# Añadir posición en el ranking
top_up.insert(0, "rank", range(1, len(top_up) + 1))
top_down.insert(0, "rank", range(1, len(top_down) + 1))

# Guardar tablas
top_up.to_csv(snakemake.output.up, sep="\t", index=False)
top_down.to_csv(snakemake.output.down, sep="\t", index=False)

# Preparar figura comparativa
combined = pd.concat([
    top_down.assign(direction="Down"),
    top_up.assign(direction="Up")
])

combined = combined.sort_values("log2FoldChange")

fig_height = max(5, 0.35 * len(combined) + 1.5)
fig, ax = plt.subplots(figsize=(9, fig_height))

if combined.empty:
    ax.text(
        0.5, 0.5,
        "No se encontraron genes diferencialmente expresados",
        ha="center",
        va="center",
        transform=ax.transAxes,
    )
    ax.set_axis_off()
else:
    colors = [
        "#d62728" if direction == "Up" else "#1f77b4"
        for direction in combined["direction"]
    ]

    ax.barh(
        combined["gene_id"],
        combined["log2FoldChange"],
        color=colors,
    )

    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("Símbolo del gen")
    ax.set_title("Top 10 genes sobreexpresados y reprimidos")

    ax.grid(axis="x", alpha=0.25)

fig.tight_layout()
fig.savefig(snakemake.output.plot, dpi=300, bbox_inches="tight")
plt.close(fig)

print(f"Genes DE totales: {len(de)}")
print(f"Genes up seleccionados: {len(top_up)}")
print(f"Genes down seleccionados: {len(top_down)}")
print("Tablas y figura del Top 10 generadas correctamente.")
