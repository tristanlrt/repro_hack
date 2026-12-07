# ReproHackathon

Ce dépôt contient nos deux projets de reproduction d'analyses RNA-seq. Chaque projet est indépendant et a son propre `README.md`, son `install.sh` et son `run.sh`.

| Dossier | Article | Ce qui est reproduit |
|---|---|---|
| [`Projet_1/`](Projet_1/README.md) | Peyrusson et al. (2020), *Nature Communications* 11:2200 | Fig. 3c et Supplementary Fig. 3 (MA-plots), comparaison avec la table DESeq2 des auteurs |
| [`Projet_2/`](Projet_2/README.md) | Hu et al. (2020), *Frontiers in Microbiology* 11:570903 | Fig. 2B (diagramme de Venn des transcrits différentiels) |

Pour lancer un projet sur une machine Linux x86_64 :

```bash
cd Projet_1        # ou Projet_2
./install.sh
./run.sh
```

Les données et les résultats intermédiaires ne sont pas dans le dépôt : `run.sh` les télécharge et les recalcule. Les figures obtenues lors de nos exécutions sont dans `figures_finales/` de chaque projet.
