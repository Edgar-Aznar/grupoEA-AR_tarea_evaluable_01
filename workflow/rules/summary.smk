rule n_de:
    input:
        expand("results/n{n}_s{seed}/deseq2_all_results.tsv", n=SIZES, seed=SEEDS),
    output:
        "results/summary/n_de.tsv",
    log:
        "logs/summary/n_de.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/count_de.py"