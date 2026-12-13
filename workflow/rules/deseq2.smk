rule deseq2:
    input:
        counts=config["data"]["counts"],
        samples="results/{subset}/samples.tsv",
    output:
        "results/{subset}/deseq2_all_results.tsv",
    log:
        "logs/{subset}/deseq2.log",
    benchmark:
        "benchmarks/{subset}/deseq2.tsv"
    threads: 4
    conda:
        "../envs/python.yaml"
    params:
        condition_column=config["design"]["condition_column"],
        covariates=config["design"]["covariates"],
        test=config["design"]["test"],
        reference=config["design"]["reference"],
        min_count=config["filter"]["min_count"],
        alpha=config["deseq2"]["alpha"],
    script:
        "../scripts/run_deseq2.py"