import sys
import pandas as pd

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold

# Leer resultados completos de DESeq2
results = pd.read_csv(snakemake.input.results, sep="\t")

# Seleccionar genes diferencialmente expresados
de = results[
    (results["padj"] < alpha) &
    (results["log2FoldChange"].abs() > lfc_threshold)
].copy()

# Ordenar por significación ajustada
de = de.sort_values("padj")

# Guardar tabla
de.to_csv(snakemake.output[0], sep="\t", index=False)

print(f"Genes DE encontrados: {len(de)}")
