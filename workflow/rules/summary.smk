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

rule calculate_metrics:
    input:
        full="results/full/deseq2_all_results.tsv",
        subsamples=expand(
            "results/n{n}_s{seed}/deseq2_all_results.tsv",
            n=SIZES,
            seed=SEEDS
        ),
    output:
        "results/summary/metrics.tsv",
    log:
        "logs/summary/metrics.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
    script:
        "../scripts/calculate_metrics.py"


rule plot_benchmark:
    input:
        full="benchmarks/full/deseq2.tsv",
        subsamples=expand("benchmarks/n{n}_s{seed}/deseq2.tsv", n=SIZES, seed=SEEDS),
    output:
        table="results/summary/benchmark.tsv",
        plot="results/summary/benchmark.png",
    log:
        "logs/summary/plot_benchmark.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_benchmark.py"

rule plot_metrics:
    input:
        "results/summary/metrics.tsv",
    output:
        "results/summary/metrics.png",
    log:
        "logs/summary/plot_metrics.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_metrics.py"
