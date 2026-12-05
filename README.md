# Krigeage des précipitations en Suisse 🌧️

Analyse géostatistique en **R** de la pluie tombée en Suisse le 8 mai 1986 (467 stations météo) :
cartographie par **krigeage ordinaire**, puis recherche de la meilleure façon de **réduire le réseau à 45 stations** en gardant une carte fiable.

![Carte de krigeage](figures/06_krigeage_100_cartes.png)

## 🎯 Objectifs

1. Mesurer la dépendance spatiale des précipitations (variogrammes).
2. Ajuster un modèle de variogramme et cartographier la pluie par krigeage.
3. Évaluer la qualité des prédictions sur des stations de test indépendantes.
4. Choisir 45 stations parmi 467 (contrainte budgétaire) en perdant le moins de précision possible.

## 📊 Données

Jeu de données `SIC` du package R `geoR` (Christensen, Diggle et Ribeiro, 2001) :
- `sic.100` : 100 stations d'apprentissage ;
- `sic.367` : 367 stations de test ;
- `sic.all` : les 467 stations (avec l'altitude).

## 🛠️ Méthodes

- **Analyse exploratoire** : répartition des stations, tendances, distribution asymétrique des pluies.
- **Variographie** : nuée variographique, variogrammes lissé et discrétisé, variogrammes directionnels (0°, 45°, 90°, 135°) → phénomène **isotrope**.
- **Ajustement** par moindres carrés pondérés (`variofit`) : le modèle **sphérique** (palier ≈ 14 500, portée ≈ 69) s'ajuste mieux que l'exponentiel.
- **Krigeage ordinaire** sur une grille de 51 × 51 points, avec carte de la variance de krigeage.
- **Validation** : erreur quadratique moyenne (MSE) et coefficient de prédictivité **Q² = 1 − MSE / Var(observations)**.
- **Planification d'expériences** (réduction à 45 stations), trois stratégies de remplissage de l'espace :
  - a) tirages aléatoires maximisant la distance minimale entre stations (`mindist`, 10 000 tirages) ;
  - b) algorithme **WSP** (`wspDesign`), avec recherche automatique du rayon d'exclusion ;
  - c) **coffee-house design** : ajout séquentiel de la station la plus éloignée de celles déjà choisies.

## ✅ Résultats

| Méthode | MSE (test) | Q² |
|---|---|---|
| Krigeage initial (100 stations) | 3175,39 | **0,743** |
| a) Maximisation de `mindist` (aléatoire) | 6443,92 | 0,483 |
| b) Algorithme WSP | 4811,87 | 0,617 |
| c) Coffee-house design | 4184,73 | **0,656** |

- Avec 100 stations, le krigeage explique **74 % de la variance** des pluies sur les stations de test.
- Avec seulement 45 stations, le **coffee-house design** est la meilleure stratégie : il répartit les stations de façon régulière et limite les zones sans mesure.
- Les méthodes a) et c) dépendent du hasard : leurs scores varient légèrement selon la graine, mais le classement reste le même.

| Stations retenues (coffee-house) | Validation : observé vs prédit (100 stations) |
|---|---|
| ![Stations](figures/08_c_coffeehouse_stations.png) | ![Validation](figures/07_krigeage_100_validation.png) |

## 💡 Limites et pistes

- Le variogramme est gardé fixe pour les 45 stations ; il serait plus rigoureux de le ré-estimer pour chaque sélection.
- Les trois méthodes ne regardent que la position des stations, pas les pluies ni l'altitude : on pourrait minimiser directement la variance de krigeage intégrée sur le territoire.

## ▶️ Reproduire l'analyse

```r
install.packages(c("geoR", "DiceDesign", "FNN"))
source("krigeage_suisse.R")   # lancer depuis le dossier du projet
```

Les figures sont créées dans `figures/` et le tableau de synthèse dans `resultats/synthese.csv` (exécution en une dizaine de secondes).

## 📁 Structure

```
├── krigeage_suisse.R      # script complet de l'analyse
├── figures/               # cartes, variogrammes, graphiques de validation
└── resultats/synthese.csv # tableau comparatif des méthodes
```

## 👤 Auteur

**Islahoudine Ahamada** — Master Mathématiques appliquées, Université Côte d'Azur
[LinkedIn](https://www.linkedin.com/in/ahamada-islahoudine-979ab328a/)

*Projet réalisé dans le cadre d'un atelier de géostatistique (M1 Mathématiques Ingénierie, 2026, sujet de B. Iooss).*
