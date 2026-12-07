# Projet 2 : cerveau de souris infectée par *Toxoplasma gondii*

Reproduction partielle de Hu et al. (2020), *Front. Microbiol.* 11:570903.

- **Objectif :** reproduire la Fig. 2B, le diagramme de Venn des transcrits différentiellement exprimés (DETs) à 11 et 33 dpi.
- **Données :** 12 échantillons RNA-seq paired-end (SRA PRJNA483261) : 3 souris infectées et 3 contrôles à 11 dpi et à 33 dpi.
- **Référence :** génome de souris GRCm38 et annotation Ensembl 100.

Workflow Snakemake où chaque étape tourne dans un conteneur Apptainer.

## Lancer le pipeline

```bash
cd Projet_2
./install.sh     # une seule fois : Apptainer, Miniforge et Snakemake 9.27.1
./run.sh -n      # affiche les 43 tâches sans rien exécuter
./run.sh         # analyse complète
```

L'analyse complète demande environ 100 Go de disque libre et prend environ 7 h sur 16 vCPU. Les FASTQ sont supprimés au fur et à mesure.

Test rapide (chromosome 19, 2 millions de paires par échantillon, moins de 2 h) :

```bash
./run.sh --config chromosome=19 max_spots=2000000
```

Sur une VM IFB, il faut lancer le pipeline depuis `/ifb/data/...`, pas depuis le lien `~/data/...` : sinon le téléchargement SRA échoue dans le conteneur.

## Étapes

```text
SRA (12 runs) ──> Trimmomatic 0.39 ──┐
                                     ├──> salmon quant ──> DESeq2 1.26.0 ──> Venn (Fig. 2B), PCA
Ensembl 100 ──> gffread ──> salmon index (sans leurres)
```

1. `telecharger_fastq` : `fasterq-dump` puis gzip (`fastq-dump -X` en mode test).
2. `trimmer` : Trimmomatic.
3. `telecharger_genome`, `telecharger_annotation`, `preparer_reference` : génome et GFF3.
4. `construire_transcriptome` : extraction des transcrits avec gffread.
5. `indexer_salmon` : index Salmon (k = 31).
6. `quantifier` : `salmon quant -l A --seqBias --gcBias --validateMappings`.
7. `deseq2` : analyse différentielle, Venn et PCA.

## Résultats

Analyse complète, DETs : `padj < 0,05` et `|log2FC| ≥ 1,5` (`figures_finales/comparaison_article.tsv`).

| Variante | 11 dpi (up / down) | 33 dpi (up / down) | Communs up / down |
|---|---:|---:|---:|
| **Article** | 936 (789 / 147) | 2 081 (1 908 / 173) | 618 / 6 |
| **séparé + padj** (par défaut) | 949 (799 / 150) | 2 110 (1 935 / 175) | 634 / 2 |
| global + padj | 1 071 (922 / 149) | 2 076 (1 864 / 212) | 751 / 8 |
| séparé + p brute | 2 362 (1 597 / 765) | 3 913 (3 207 / 706) | 986 / 55 |
| global + p brute | 2 623 (1 792 / 831) | 4 035 (3 343 / 692) | 1 162 / 66 |

- La variante par défaut est la plus proche de l'article. Avec la p brute, on trouve 2 à 3 fois trop de DETs.
- Salmon assigne 76 à 91 % des lectures selon l'échantillon.
- Salmon n'est pas strictement déterministe en multithread : deux exécutions complètes ont donné 946 puis 949 DETs à 11 dpi.

Fichiers produits dans `results/deseq2/complet_complet/` (`chr19_sub2000000` en mode test) :
- `venn_dets.pdf` : Fig. 2B reproduite, à côté des chiffres de l'article ;
- `pca.pdf` : PCA des 12 échantillons ;
- `comparaison_article.tsv` : nombre de DETs des 4 variantes et de l'article ;
- `resultats_d11.tsv`, `resultats_d33.tsv` : résultats DESeq2 complets ;
- `comptes_transcrits.tsv` : matrice de comptes.

Le dossier `figures_finales/` contient les figures de notre exécution.

## Choix faits

| Point non précisé par l'article | Choix |
|---|---|
| Correspondance runs SRA / échantillons | Reconstruite depuis le champ `LibraryName` de SRA et les codes T111…C333 du Table 1 (`config/samples.tsv`). |
| Paramètres Trimmomatic | Paramètres par défaut du manuel : `ILLUMINACLIP:TruSeq3-PE-2.fa:2:30:10:2:True LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36`. |
| Transcriptome | Extrait du génome et du GFF3 avec gffread. |
| Index Salmon | Sans leurres (`decoys: false` dans la config). |
| Version de DESeq2 | L'article cite « v.3.6.1 », qui est la version de R. Nous utilisons DESeq2 1.26.0, livré avec R 3.6.1. |
| Comptages | `NumReads` de Salmon arrondis, par transcrit : la Fig. 2B compte des transcrits. |
| Design DESeq2 | `separe` : un DESeq2 par temps sur 6 souris (par défaut). `global` : un DESeq2 sur les 12 souris. |
| Seuil de p-value | Les Méthodes disent P < 0,05, les Résultats *adjusted* P < 0,05. `padj` par défaut : c'est lui qui redonne les chiffres de l'article. |

Ces réglages sont dans la section `deseq2:` de `config/config.yaml` (`modele`, `colonne_p`, `seuil_p`, `seuil_log2fc`).

## Conteneurs

| Outil | Version | Image |
|---|---|---|
| sra-tools | 3.1.0 | Damona (Zenodo 10894351) |
| wget | 1.24.5 | Damona (Zenodo 14415567) |
| Trimmomatic | 0.39 | Damona (Zenodo 22145522) |
| Salmon | 1.2.0 | Damona (Zenodo 22144681) |
| gffread | 0.12.7 | Damona (Zenodo 8037039) |
| R + DESeq2 | 3.6.1 + 1.26.0 | Biocontainers `bioconductor-deseq2:1.26.0--r36he1b5a44_0` (recette équivalente : `containers/deseq2-1.26/Dockerfile`) |

## Structure

| Fichier | Rôle |
|---|---|
| `install.sh`, `run.sh` | Installation et lancement. |
| `config/config.yaml` | Paramètres, mode test ou complet, images des outils. |
| `config/samples.tsv` | Les 12 échantillons, leur code, l'infection et le temps. |
| `config/TruSeq3-PE-2.fa` | Adaptateurs pour Trimmomatic. |
| `workflow/Snakefile`, `workflow/regles/*.smk` | Règles Snakemake. |
| `workflow/scripts/deseq2.R` | Analyse DESeq2, Venn et PCA. |

Les données (`data/`) et les résultats (`results/`, `logs/`) sont créés par le pipeline et ne sont pas versionnés.
