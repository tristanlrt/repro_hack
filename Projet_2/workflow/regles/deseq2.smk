# L'article cite « DEseq2 v.3.6.1 », qui est la version de R : DESeq2 1.26.0 (Bioconductor 3.10).

rule deseq2:
    input:
        samples=config["samples"],
        script="workflow/scripts/deseq2.R",
        quant=expand("results/salmon/{{ref}}_{{lect}}/{srr}/quant.sf", srr=SAMPLES)
    output:
        comptes="results/deseq2/{ref}_{lect}/comptes_transcrits.tsv",
        d11="results/deseq2/{ref}_{lect}/resultats_d11.tsv",
        d33="results/deseq2/{ref}_{lect}/resultats_d33.tsv",
        comparaison="results/deseq2/{ref}_{lect}/comparaison_article.tsv",
        venn="results/deseq2/{ref}_{lect}/venn_dets.pdf",
        pca="results/deseq2/{ref}_{lect}/pca.pdf"
    log:
        "logs/deseq2/{ref}_{lect}.log"
    container:
        config["containers"]["deseq2"]
    params:
        modele=config["deseq2"]["modele"],
        colonne_p=config["deseq2"]["colonne_p"],
        seuil_p=config["deseq2"]["seuil_p"],
        seuil_lfc=config["deseq2"]["seuil_log2fc"]
    shell:
        """
        Rscript {input.script} {input.samples} \
            {output.comptes} {output.d11} {output.d33} {output.comparaison} {output.venn} {output.pca} \
            {params.modele} {params.colonne_p} {params.seuil_p} {params.seuil_lfc} \
            {input.quant} > {log} 2>&1
        """
