rule software_versions:
    output:
        "logs/software_versions.txt",
    log:
        "logs/software_versions.log",
    conda:
        "../envs/python.yaml"
    params:
        snakemake_version=SNAKEMAKE_VERSION,
        packages=["pandas", "numpy", "matplotlib", "pydeseq2", "gseapy"],
    script:
        "../scripts/software_versions.py"