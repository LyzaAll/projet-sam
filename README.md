# sam_analysis.py — Résumé des reads mal mappés d'un fichier SAM

Script Python qui lit un fichier de mapping au format SAM et compte les reads « mal mappés » :

- les reads **non mappés** (bit 4 du FLAG) ;
- les reads **partiellement mappés** (soft clipping `S` dans le CIGAR) ;
- les **paires** dont un read est entièrement mappé et l'autre non mappé ;
- les **paires** dont un read est entièrement mappé et l'autre partiellement mappé.

## Prérequis

- Python 3 (aucun module à installer : seuls `sys` et `os` sont utilisés).

Vérifier la version :

```bash
python3 --version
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

Sortie obtenue :

```
Partially mapped: Clone1-333902 147 97M3S
Partially mapped: Clone1-323732 147 5S95M

Summary of results:
Unmapped reads: 0
Partially mapped reads: 2
Fully mapped + unmapped pairs: 0
Fully mapped + partially mapped pairs: 2
```

Pour chaque read partiellement mappé, le script affiche son nom (QNAME), son FLAG et son CIGAR, puis le résumé.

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

## Référence

Format SAM et FLAG : https://www.samformat.info/sam-format-flag

## Autrices

- Stacy OBATSA — stacy.obatsa@etu.umontpellier.fr
- Lyza ALLAOUI — lyza.allaoui@etu.umontpellier.fr
