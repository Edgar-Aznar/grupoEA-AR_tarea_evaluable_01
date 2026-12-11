rule export_de_genes:
    input:
        results="results/full/deseq2_all_results.tsv",
    output:
        "results/full/deseq2_de_genes.tsv",
    log:
        "logs/full/export_de_genes.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/export_de_genes.py"


rule volcano_plot:
    input:
        "results/full/deseq2_all_results.tsv",
    output:
        "results/full/volcano.png",
    log:
        "logs/full/volcano.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/plot_volcano.py"


rule ma_plot:
    input:
        "results/full/deseq2_all_results.tsv",
    output:
        "results/full/ma.png",
    log:
        "logs/full/ma.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/plot_ma.py"


rule top10_genes:
    input:
        "results/full/deseq2_all_results.tsv",
    output:
        up="results/full/top10_up_genes.tsv",
        down="results/full/top10_down_genes.tsv",
        plot="results/full/top10_genes.png",
    log:
        "logs/full/top10_genes.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/export_top10.py"
