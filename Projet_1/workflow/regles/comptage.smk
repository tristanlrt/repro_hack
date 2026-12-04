rule compter:
    input:
        bam=expand("results/bam/{{variante}}/{srr}.bam", srr=SAMPLES),
        bai=expand("results/bam/{{variante}}/{srr}.bam.bai", srr=SAMPLES),
        gff="data/ref/reference.gff"
    output:
        "results/counts/{variante}/counts.txt"
    log:
        "logs/featurecounts/{variante}.log"
    container:
        config["containers"]["subread"]
    threads: config["threads"]
    shell:
        "featureCounts -t gene -g ID -s 1 -F GTF -T {threads} -a {input.gff} -o {output} {input.bam} 2> {log}"
