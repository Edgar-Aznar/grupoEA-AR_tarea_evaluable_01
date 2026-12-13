import sys
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold

# Leer resultados completos de DESeq2
res = pd.read_csv(snakemake.input[0], sep="\t")

# Comprobar columnas
required = {"log2FoldChange", "padj"}
if not required.issubset(res.columns):
    raise ValueError("Faltan columnas necesarias para el volcano plot")

# Eliminar valores ausentes para representar los puntos
res = res.dropna(subset=["log2FoldChange", "padj"]).copy()

# Evitar problemas con -log10(0)
positive = res.loc[res["padj"] > 0, "padj"]
floor = positive.min() / 10 if not positive.empty else 1e-300

res["neg_log10_padj"] = -np.log10(res["padj"].clip(lower=floor))

# Clasificar genes
de = (
    (res["padj"] < alpha) &
    (res["log2FoldChange"].abs() > lfc_threshold)
)

up = de & (res["log2FoldChange"] > lfc_threshold)
down = de & (res["log2FoldChange"] < -lfc_threshold)

# Crear figura
fig, ax = plt.subplots(figsize=(8, 6))

ax.scatter(
    res.loc[~de, "log2FoldChange"],
    res.loc[~de, "neg_log10_padj"],
    color="grey", s=8, alpha=0.4, label="No DE"
)

ax.scatter(
    res.loc[up, "log2FoldChange"],
    res.loc[up, "neg_log10_padj"],
    color="firebrick", s=9, alpha=0.6, label="Up"
)

ax.scatter(
    res.loc[down, "log2FoldChange"],
    res.loc[down, "neg_log10_padj"],
    color="royalblue", s=9, alpha=0.6, label="Down"
)

# Líneas de referencia
ax.axhline(-np.log10(alpha), linestyle="--", color="black")
ax.axvline(lfc_threshold, linestyle="--", color="black")
ax.axvline(-lfc_threshold, linestyle="--", color="black")

ax.set_xlabel("log2 Fold Change")
ax.set_ylabel("-log10(padj)")
ax.set_title("Volcano plot: tumor frente a normal")
ax.legend()

fig.tight_layout()
fig.savefig(snakemake.output[0], dpi=300)
plt.close(fig)

print(f"Genes representados: {len(res)}")
print(f"Genes DE: {de.sum()}")
