rule mapper:
    input:
        fastq="results/trimmed/{variante}/{srr}.trimmed.fastq.gz",
        index=multiext("results/index/reference", ".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt")
    output:
        bam="results/bam/{variante}/{srr}.bam",
        bai="results/bam/{variante}/{srr}.bam.bai"
    log:
        "logs/bowtie/{variante}/{srr}.log"
    container:
        config["containers"]["bowtie"]
    threads: config["threads"]
    shell:
        """
        bowtie -p {threads} -S results/index/reference <(gunzip -c {input.fastq}) 2> {log} | samtools sort -@ {threads} > {output.bam}
        samtools index {output.bam}
        """
