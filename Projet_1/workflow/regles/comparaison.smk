rule comparer:
    input:
        counts=expand("results/counts/{variante}/counts.txt", variante=VARIANTES),
        cutadapt=expand("logs/cutadapt/{variante}/{srr}.log", variante=VARIANTES, srr=SAMPLES),
        bowtie=expand("logs/bowtie/{variante}/{srr}.log", variante=VARIANTES, srr=SAMPLES),
        samples=config["samples"],
        auteurs="data/ref/auteurs_deseq2.xls.gz"
    output:
        echantillons="results/comparaison/echantillons.tsv",
        variantes="results/comparaison/variantes.tsv",
        genes="results/comparaison/genes_vs_auteurs.tsv",
        resume="results/comparaison/resume.txt",
        figure="results/figures/log2fc_vs_auteurs.pdf"
    params:
        reference=REFERENCE,
        variantes=" ".join(VARIANTES)
    container:
        config["containers"]["deseq2"]
    shell:
        "Rscript workflow/scripts/comparaison.R {input.samples} {input.auteurs} {params.reference} {output.echantillons} {output.variantes} {output.genes} {output.resume} {output.figure} {params.variantes}"
