import sys

import pandas as pd

# Todo lo que imprima el script, errores incluidos, va al fichero de log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold

# Una fila por submuestra: n, seed y número de genes DE
rows = []
for path in snakemake.input:
    # "results/n3_s1/deseq2_all_results.tsv" -> "n3_s1" -> n = 3, seed = 1
    subset = path.split("/")[1]
    n_text, seed_text = subset[1:].split("_s")

    res = pd.read_csv(path, sep="\t", index_col=0)
    is_de = (res["padj"] < alpha) & (res["log2FoldChange"].abs() > lfc_threshold)
    rows.append({"n": int(n_text), "seed": int(seed_text), "n_de": int(is_de.sum())})

table = pd.DataFrame(rows).sort_values(["n", "seed"])
table.to_csv(snakemake.output[0], sep="\t", index=False)
print(table)