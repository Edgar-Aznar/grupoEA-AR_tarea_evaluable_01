import sys

import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# Leer la tabla de métricas
metrics = pd.read_csv(snakemake.input[0], sep="\t")

metric_names = [
    "n_de",
    "sensitivity",
    "fdp",
    "jaccard",
    "spearman_lfc",
]

# Comprobar que existen todas las columnas necesarias
required = {"n", "seed"} | set(metric_names)
missing = required - set(metrics.columns)

if missing:
    raise ValueError(f"Faltan columnas: {sorted(missing)}")

# Comprobar que no hay combinaciones n-seed duplicadas
if metrics.duplicated(["n", "seed"]).any():
    raise ValueError("Hay combinaciones de n y seed duplicadas")

# Calcular media y desviación típica entre semillas
summary = metrics.groupby("n")[metric_names].agg(["mean", "std"])

sizes = sorted(metrics["n"].unique())

print("Número de semillas por tamaño:")
print(metrics.groupby("n")["seed"].nunique())

# Crear cinco paneles
fig, axes = plt.subplots(2, 3, figsize=(15, 8))
axes = axes.flatten()

titles = {
    "n_de": "Genes diferencialmente expresados",
    "sensitivity": "Sensibilidad",
    "fdp": "Falsos descubrimientos (FDP)",
    "jaccard": "Índice Jaccard",
    "spearman_lfc": "Correlación de Spearman",
}

for i, metric in enumerate(metric_names):
    ax = axes[i]

    means = summary[metric]["mean"]
    stds = summary[metric]["std"].fillna(0)

    ax.errorbar(
        sizes,
        means.loc[sizes],
        yerr=stds.loc[sizes],
        marker="o",
        capsize=4,
        linewidth=1.5,
    )

    ax.set_title(titles[metric])
    ax.set_xlabel("Muestras por grupo")
    ax.set_xticks(sizes)
    ax.grid(alpha=0.3)

    if metric != "n_de":
        if metric == "spearman_lfc":
            ax.set_ylim(-1, 1)
        else:
            ax.set_ylim(0, 1)

    if metric == "n_de":
        ax.set_ylabel("Número de genes")
    else:
        ax.set_ylabel("Valor de la métrica")

# Ocultar el sexto panel, que no necesitamos
axes[5].set_visible(False)

fig.suptitle(
    "Estabilidad del análisis diferencial según el tamaño muestral",
    fontsize=14,
)

fig.tight_layout()
fig.savefig(snakemake.output[0], dpi=300)
plt.close(fig)

print("\nMedias y desviaciones típicas:")
print(summary.round(3))
print("\nFigura generada correctamente.")
