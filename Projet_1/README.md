# Projet 1 : persisters intracellulaires de *Staphylococcus aureus*

Reproduction partielle de Peyrusson F. et al. (2020), *Intracellular Staphylococcus aureus persisters upon antibiotic exposure*, Nature Communications 11:2200.

- **Objectif :** reproduire la Supplementary Fig. 3 (MA-plot de tous les gènes) et la Fig. 3c (MA-plot des gènes de la traduction).
- **Données :** 6 échantillons RNA-seq single-end (GEO GSE139659) : 3 persisters et 3 contrôles.
- **Référence :** génome de *S. aureus* NCTC 8325 (NCBI CP000253.1) et son annotation GFF3.

Workflow Snakemake où chaque étape tourne dans un conteneur Apptainer, avec les versions d'outils de l'article.

## Lancer le pipeline

Sur une machine Linux x86_64 avec environ 70 Go de disque libre :

```bash
cd Projet_1
./install.sh     # une seule fois : Apptainer, Miniforge et Snakemake 9.27.1
./run.sh -n      # affiche les 72 tâches sans rien exécuter
./run.sh         # analyse complète
```

Durée : 3 h 24 sur 16 vCPU, environ 4 h 45 sur 4 vCPU. Le calcul étant long, il vaut mieux le lancer dans une session `tmux`.

## Étapes

```text
SRA (6 runs) ──> cutadapt 1.11 ──> Bowtie 0.12.7 + samtools ──> featureCounts ──> DESeq2 1.16.1 ──> MA-plots
NCBI (génome + GFF) ──> index Bowtie ──┘                                    KEGG + AureoWiki ──┘
Table DESeq2 des auteurs (GEO) ──> comparaison avec nos résultats
```

1. `telecharger_fastq` : `fasterq-dump`, puis gzip.
2. `telecharger_genome`, `telecharger_annotation` : `wget`.
3. `indexer_genome` : `bowtie-build`.
4. `trimmer` : `cutadapt -q 20 -m 25`.
5. `mapper` : `bowtie`, puis `samtools sort` et `samtools index`.
6. `compter` : `featureCounts -s 1`.
7. `telecharger_kegg`, `telecharger_aureowiki` : listes de gènes de la traduction et noms des gènes.
8. `deseq2` : analyse différentielle (`padj < 0,05`) et figures.
9. `telecharger_auteurs`, `comparer` : comparaison avec la table DESeq2 des auteurs.

Les étapes 4 à 6 sont lancées avec 4 réglages de cutadapt (`-q 20`, `-q 10`, `-q 30`, `-q 20 -a AGATCGGAAGAGC`) pour mesurer l'effet de ce choix. Seul `-q 20` sert aux figures.

## Résultats

| | Notre reproduction | Article | Table GEO des auteurs |
|---|---:|---:|---:|
| Gènes différentiellement exprimés (`padj < 0,05`) | 1 482 | 1 477 | 1 479 |
| Up chez les persisters | 711 | 710 | 711 |
| Down chez les persisters | 771 | 767 | 768 |

- 1 350 DEG sont communs avec les auteurs. Les log2FC sont corrélés à 0,92.
- Les 4 réglages de cutadapt changent le nombre de DEG de 3 au plus.

Fichiers produits :
- `results/figures/` : MA-plots, PCA, volcano plot, log2FC comparés à ceux des auteurs.
- `results/deseq2/` : table DESeq2 complète et résumé.
- `results/comparaison/` : comparaison avec les auteurs et entre réglages de cutadapt.

Le dossier `figures_finales/` contient les figures de notre exécution.

## Choix faits

| Point non précisé par l'article | Choix |
|---|---|
| Adaptateurs | Pas d'option `-a`, comme la commande du sujet. Avec `-a`, on trouve 1 483 DEG au lieu de 1 482. |
| Seuil de qualité | `-q 20`, valeur du sujet. |
| Orientation de la librairie | `-s 1`, vérifiée sur 200 000 lectures. |
| Gènes de la traduction | Deux listes KEGG : stricte (92 gènes : 03010, 00970, 03012) et élargie (182 gènes : + 03009, 03016). La liste élargie est la plus proche de la Fig. 3c. |
| Option `--extraAttributes` de featureCounts | Retirée : elle n'existe pas dans Subread 1.4.6-p3. Les noms des gènes viennent d'AureoWiki. |

## Conteneurs

| Outil | Version | Image |
|---|---|---|
| sra-tools | 3.1.0 | Damona (Zenodo) |
| wget | 1.24.5 | Damona (Zenodo) |
| cutadapt | 1.11 | `tristanlrt/cutadapt:1.11` |
| Bowtie + samtools | 0.12.7 + 1.9 | `tristanlrt/bowtie:0.12.7` |
| Subread (featureCounts) | 1.4.6-p3 | `tristanlrt/subread:1.4.6-p3` |
| R + DESeq2 | 3.4.1 + 1.16.1 | `tristanlrt/deseq2:1.16` |

Damona ne proposait pas ces versions de cutadapt, Bowtie, Subread et DESeq2. Nous avons construit ces images (recettes dans `containers/`) et les avons publiées sur Docker Hub.

## Structure

| Fichier | Rôle |
|---|---|
| `install.sh`, `run.sh` | Installation et lancement. |
| `config/config.yaml` | Paramètres, URLs et images des outils. |
| `config/samples.tsv` | Les 6 échantillons et leur condition. |
| `workflow/Snakefile`, `workflow/regles/*.smk` | Règles Snakemake. |
| `workflow/scripts/deseq2.R` | Analyse DESeq2 et figures. |
| `workflow/scripts/comparaison.R` | Comparaison avec les auteurs et entre réglages de cutadapt. |
| `containers/*/Dockerfile` | Recettes des 4 images construites. |

Les données (`data/`) et les résultats (`results/`, `logs/`) sont créés par le pipeline et ne sont pas versionnés.
