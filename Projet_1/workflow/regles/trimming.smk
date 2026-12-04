rule trimmer:
    input:
        "data/raw/{srr}.fastq.gz"
    output:
        "results/trimmed/{variante}/{srr}.trimmed.fastq.gz"
    log:
        "logs/cutadapt/{variante}/{srr}.log"
    container:
        config["containers"]["cutadapt"]
    params:
        options=lambda wildcards: config["cutadapt"]["variantes"][wildcards.variante]
    shell:
        "cutadapt {params.options} -o {output} {input} > {log}"
