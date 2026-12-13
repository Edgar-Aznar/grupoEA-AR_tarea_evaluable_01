rule enrichment:
    input:
        "results/{subset}/deseq2_all_results.tsv",
    output:
        "results/{subset}/enrichment/{library}_{direction}.tsv",
    log:
        "logs/{subset}/enrichment/{library}_{direction}.log",
    conda:
        "../envs/python.yaml"
    params:
        gene_set=lambda wildcards: config["enrichment"]["libraries"][wildcards.library],
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    retries: 2
    script:
        "../scripts/enrich.py"

rule plot_enrichment:
    input:
        "results/{subset}/enrichment/{library}_{direction}.tsv",
    output:
        "results/{subset}/enrichment/{library}_{direction}.png",
    log:
        "logs/{subset}/enrichment/{library}_{direction}_plot.log",
    params:
        alpha=config["deseq2"]["alpha"],
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_enrichment.py"
