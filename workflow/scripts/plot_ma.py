import sys
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold

# Leer resultados completos de DESeq2
res = pd.read_csv(snakemake.input[0], sep="\t")

# Comprobar columnas necesarias
required = {"baseMean", "log2FoldChange", "padj"}
missing = required - set(res.columns)

if missing:
    raise ValueError(f"Faltan columnas: {sorted(missing)}")

# Eliminar valores ausentes
res = res.dropna(subset=list(required)).copy()

# Clasificar genes DE
de = (
    (res["padj"] < alpha) &
    (res["log2FoldChange"].abs() > lfc_threshold)
)

up = de & (res["log2FoldChange"] > lfc_threshold)
down = de & (res["log2FoldChange"] < -lfc_threshold)

# Crear MA plot
fig, ax = plt.subplots(figsize=(8, 6))

# Se suma 1 para poder representar genes con baseMean = 0
x = res["baseMean"] + 1

ax.scatter(
    x.loc[~de],
    res.loc[~de, "log2FoldChange"],
    color="grey", s=8, alpha=0.4, label="No DE"
)

ax.scatter(
    x.loc[up],
    res.loc[up, "log2FoldChange"],
    color="firebrick", s=9, alpha=0.6, label="Up"
)

ax.scatter(
    x.loc[down],
    res.loc[down, "log2FoldChange"],
    color="royalblue", s=9, alpha=0.6, label="Down"
)

ax.set_xscale("log")
ax.axhline(0, linestyle="--", color="black")
ax.axhline(lfc_threshold, linestyle=":", color="black")
ax.axhline(-lfc_threshold, linestyle=":", color="black")

ax.set_xlabel("baseMean + 1 (escala logarítmica)")
ax.set_ylabel("log2 Fold Change")
ax.set_title("MA plot: tumor frente a normal")
ax.legend()

fig.tight_layout()
fig.savefig(snakemake.output[0], dpi=300)
plt.close(fig)

print(f"Genes representados: {len(res)}")
print(f"Genes DE: {de.sum()}")
