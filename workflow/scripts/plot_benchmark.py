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
    rows.append({"n": int(n_text), "seed": int(seed_text), "seconds": bench.loc[0, "s"]})

table = pd.DataFrame(rows).sort_values(["n", "seed"])
table.to_csv(snakemake.output.table, sep="\t", index=False)

# Tiempo de la cohorte completa, como referencia
full_seconds = pd.read_csv(snakemake.input.full, sep="\t").loc[0, "s"]

# Media y desviación típica entre semillas para cada n
summary = table.groupby("n")["seconds"].agg(["mean", "std"])
print(summary)
print(f"full: {full_seconds:.1f} s")

# Figura: cada semilla como un punto, la media ± DT por n, y full como referencia
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(table["n"], table["seconds"], color="grey", alpha=0.6, label="Cada semilla")
ax.errorbar(summary.index, summary["mean"], yerr=summary["std"], color="black", marker="o", capsize=4, label="Media ± DT")
ax.axhline(full_seconds, color="firebrick", linestyle="--", label="Cohorte completa (75 muestras)")
ax.set_xticks(summary.index)
ax.set_xlabel("n (muestras por grupo)")
ax.set_ylabel("Tiempo de DESeq2 (s)")
ax.set_title("Tiempo de ejecución de DESeq2 frente a n")
ax.legend()
fig.tight_layout()
fig.savefig(snakemake.output.plot, dpi=150)
plt.close(fig)