FROM mambaorg/micromamba:1.5.8
RUN micromamba install -y -n base -c conda-forge -c bioconda r-base=3.6.1 bioconductor-deseq2=1.26.0 && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH
