rule prepare_full:
    input:
        counts=config["data"]["counts"],
        metadata=config["data"]["metadata"],
    output:
        "results/full/samples.tsv",
    log:
        "logs/full/prepare_full.log",
    conda:
        "../envs/python.yaml"
    params:
        condition_column=config["design"]["condition_column"],
        covariates=config["design"]["covariates"],
        test=config["design"]["test"],
        reference=config["design"]["reference"],
    script:
        "../scripts/prepare_samples.py"
        

rule subsample:
    input:
        "results/full/samples.tsv",
    output:
        "results/n{n}_s{seed}/samples.tsv",
    log:
        "logs/n{n}_s{seed}/subsample.log",
    conda:
        "../envs/python.yaml"
    params:
        condition_column=config["design"]["condition_column"],
        test=config["design"]["test"],
        reference=config["design"]["reference"],
        match_by=config["subsampling"]["match_by"],
    script:
        "../scripts/subsample.py"
