import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Todo lo que imprima el script, errores incluidos, va al fichero de log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# Una fila por submuestra: n, seed y segundos que tardó DESeq2
rows = []
for path in snakemake.input.subsamples:
    # "benchmarks/n3_s1/deseq2.tsv" -> "n3_s1" -> n = 3, seed = 1
    subset = path.split("/")[1]
    n_text, seed_text = subset[1:].split("_s")
    bench = pd.read_csv(path, sep="\t")
    rows.append({
        "n": int(n_text),
        "seed": int(seed_text),
        "seconds": bench.loc[0, "s"],
        "cpu_seconds": bench.loc[0, "cpu_time"],
    })
table = pd.DataFrame(rows).sort_values(["n", "seed"])
table.to_csv(snakemake.output.table, sep="\t", index=False)

# Tiempos de la cohorte completa, como referencia
full_bench = pd.read_csv(snakemake.input.full, sep="\t")
full_times = {"seconds": full_bench.loc[0, "s"], "cpu_seconds": full_bench.loc[0, "cpu_time"]}
print(table.groupby("n")[["seconds", "cpu_seconds"]].agg(["mean", "std"]))
print(f"full: {full_times}")

# Figura con dos paneles: tiempo real y tiempo de CPU
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
panels = [
    (axes[0], "seconds", "Tiempo real (s)"),
    (axes[1], "cpu_seconds", "Tiempo de CPU (s)"),
]
for ax, column, ylabel in panels:
    summary = table.groupby("n")[column].agg(["mean", "std"])
    ax.scatter(table["n"], table[column], color="grey", alpha=0.6, label="Cada semilla")
    ax.errorbar(summary.index, summary["mean"], yerr=summary["std"], color="black", marker="o", capsize=4, label="Media ± DT")
    ax.axhline(full_times[column], color="firebrick", linestyle="--", label="Cohorte completa (75 muestras)")
    ax.set_xticks(summary.index)
    ax.set_xlabel("n (muestras por grupo)")
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)
    ax.legend()
fig.suptitle("Tiempo de DESeq2 frente a n")
fig.tight_layout()
fig.savefig(snakemake.output.plot, dpi=150)
plt.close(fig)