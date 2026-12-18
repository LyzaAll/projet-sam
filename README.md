# sam_analysis.py — Résumé des reads mal mappés d'un fichier SAM

Script Python qui lit un fichier de mapping au format SAM et :

1. compte les reads « mal mappés » :
   - les reads **non mappés** (bit 4 du FLAG) ;
   - les reads **partiellement mappés** (soft clipping `S` dans le CIGAR) ;
   - les **paires** dont un read est entièrement mappé et l'autre non mappé ;
   - les **paires** dont un read est entièrement mappé et l'autre partiellement mappé ;
2. dessine un **graphique (strip plot)** des valeurs de **MAPQ** en fonction du **motif CIGAR**.

## Prérequis

- **Python 3**
- **matplotlib** (uniquement pour le graphique)

Vérifier la version de Python :

```bash
python3 --version
```

Installer matplotlib :

```bash
pip install matplotlib
```

## Installation

```bash
git clone https://github.com/LyzaAll/projet-sam.git
cd projet-sam
```

## Utilisation

```bash
python3 sam_analysis.py <fichier.sam>
```

Exemple avec le fichier de test fourni (`mapping.sam`) :

```bash
python3 sam_analysis.py mapping.sam
```

Sortie obtenue dans le terminal :

```
Partially mapped: Clone1-333902 147 97M3S
Partially mapped: Clone1-323732 147 5S95M

Summary of results:
Unmapped reads: 0
Partially mapped reads: 2
Fully mapped + unmapped pairs: 0
Fully mapped + partially mapped pairs: 2

Graph saved in: MAPQ_CIGAR.png
```

Pour chaque read partiellement mappé, le script affiche son nom (QNAME), son FLAG et son CIGAR. Il affiche ensuite le résumé, puis le nom de l'image du graphique.

## Le graphique : MAPQ en fonction du motif CIGAR

Le script enregistre aussi un graphique dans le fichier `MAPQ_CIGAR.png`, dans le dossier où il est lancé.

![Strip plot MAPQ / motif CIGAR](MAPQ_CIGAR.png)

- **MAPQ** (colonne 5) : qualité du mapping, de 0 (position du read pas sûre) à 60 (position sûre).
- **Motif CIGAR** : le CIGAR (colonne 6) sans les nombres. Par exemple, `100M` devient `M`, `94M1D6M` devient `MDM` (délétion), `80M1I19M` devient `MIM` (insertion) et `97M3S` devient `MS` (soft clipping). On regroupe ainsi les reads qui ont le même type d'alignement.

C'est un **strip plot** : chaque read est un point, placé dans la colonne de son motif. Les points sont un peu décalés au hasard vers la gauche ou la droite pour ne pas se superposer. Ce type de graphique permet de voir les nombreuses observations du fichier (plus de 42 000 reads).

Sur `mapping.sam`, presque tous les reads ont le motif `M`, avec des MAPQ de 0 à 60. Les reads avec une insertion ou une délétion ont presque tous une MAPQ de 60.

## Messages d'erreur

Avant l'analyse, le script vérifie l'entrée. Il s'arrête avec un message si :

| Situation | Message |
|---|---|
| aucun fichier n'est donné | `Error: you must give a SAM file.` |
| le fichier n'existe pas | `Error: the file x does not exist.` |
| c'est un répertoire | `Error: x is not a file.` |
| le fichier n'est pas lisible | `Error: the file x is not readable.` |
| le fichier est vide | `Error: the file x is empty.` |

## Fonctionnement (structures de données)

1. Les lignes d'en-tête (qui commencent par `@`) sont ignorées.
2. Chaque ligne d'alignement est découpée sur les tabulations → **liste** de colonnes (`col_line`).
3. Toutes ces listes sont stockées dans une **liste de listes** (`alignments`).
4. Les lignes sont regroupées par nom de read dans un **dictionnaire** (`read_pairs`) : clé = QNAME, valeur = liste des lignes de ce read (2 lignes pour une paire).
5. Les catégories sont déterminées avec le FLAG (bits 4, 8, 64, 128) et le CIGAR (colonne 6).
6. Pour le graphique, un second **dictionnaire** (`mapq_by_motif`) associe à chaque motif CIGAR (clé) la liste de ses valeurs de MAPQ (valeur).

## Référence

Format SAM et FLAG : https://www.samformat.info/sam-format-flag

## Autrices

- Stacy OBATSA - Développement initial du script Python, analyse des données SAM et identification des reads mal mappés.
- Lyza ALLAOUI - Corrections et améliorations du script, ajout de la visualisation MAPQ/CIGAR et rédaction du README.
