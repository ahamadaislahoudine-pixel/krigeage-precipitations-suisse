# Krigeage des précipitations en Suisse

Analyse géostatistique en R de la pluie tombée en Suisse le 8 mai 1986, mesurée par 467 stations météo. Le projet modélise la structure spatiale de la pluie par un variogramme, cartographie la pluie par krigeage ordinaire avec son incertitude, valide les prédictions, puis cherche la meilleure façon de réduire le réseau à 45 stations.

![Pluie estimée par krigeage](figures/C_carte_krigeage.png)

## Résultats en bref

- La pluie est **spatialement corrélée jusqu'à environ 70 km**, de la même façon dans toutes les directions (phénomène isotrope).
- Avec 100 stations, le krigeage explique **74 % de la variance** des pluies sur 367 stations de test indépendantes (Q² = 0,743).
- L'incertitude annoncée par le krigeage est **fiable** : en validation croisée, les erreurs divisées par l'écart-type de krigeage ont une moyenne de -0,02 et une moyenne des carrés de 0,98, très proches des valeurs théoriques 0 et 1.
- Avec seulement 45 stations, le **coffee-house design** garde un Q² de 0,656 : il perd moins de précision que les autres stratégies.

## Données

Jeu de données `SIC` du package R `geoR` (Christensen, Diggle et Ribeiro, 2001) :
- `sic.100` : 100 stations d'apprentissage ;
- `sic.367` : 367 stations de test ;
- `sic.all` : les 467 stations, avec l'altitude.

![Les 467 stations](figures/A_carte_stations.png)

La pluie est forte à l'ouest, au nord et au sud des Alpes (Tessin), plus faible au centre et à l'est. Les stations proches ont des valeurs proches : c'est cette dépendance spatiale que le krigeage exploite.

## 1. Structure spatiale : le variogramme

On modélise la pluie comme une fonction aléatoire $Z(x)$ stationnaire. Sa dépendance spatiale se mesure par le **variogramme**, la demi-variance de l'écart entre deux points distants de $h$ :

$$\gamma(h) = \frac{1}{2}\,\mathbb{E}\big[(Z(x+h) - Z(x))^2\big]$$

Il s'estime à partir des paires de stations (estimateur de Matheron), en regroupant les distances par classes :

$$\hat{\gamma}(h_k) = \frac{1}{2\,|N(h_k)|} \sum_{(i,j) \in N(h_k)} (z_i - z_j)^2$$

Deux modèles sont ajustés par **moindres carrés pondérés** par le nombre de paires, en minimisant $\sum_k |N(h_k)|\,(\hat{\gamma}(h_k) - \gamma_\theta(h_k))^2$ :

- **sphérique** : $\gamma(h) = c\left(\frac{3h}{2a} - \frac{h^3}{2a^3}\right)$ si $h \le a$, et $\gamma(h) = c$ au-delà ;
- **exponentiel** : $\gamma(h) = c\,(1 - e^{-h/a})$, de portée pratique $3a$.

![Variogramme expérimental et modèles ajustés](figures/B_variogramme_modeles.png)

| Modèle | Palier | Portée | Critère pondéré |
|---|---|---|---|
| Sphérique | 14 525 | 69 km | **2,09 × 10¹⁰** |
| Exponentiel | 14 821 | 83 km (pratique) | 2,40 × 10¹⁰ |

Le modèle sphérique s'ajuste mieux : il monte presque linéairement près de l'origine puis atteint son palier à 69 km. Au-delà de cette portée, deux stations ne s'apportent plus d'information. Les variogrammes directionnels (0°, 45°, 90°, 135°) ont la même allure : on garde un modèle isotrope. Pour le krigeage, on retient un modèle sphérique de palier 15 000 et de portée 70 km.

## 2. Estimation : le krigeage ordinaire

Le krigeage prédit la pluie en un point $x_0$ par une combinaison linéaire des observations :

$$\hat{Z}(x_0) = \sum_{i=1}^{n} \lambda_i\, Z(x_i), \qquad \sum_{i=1}^{n} \lambda_i = 1$$

Les poids sont ceux qui **minimisent la variance de l'erreur** sous la contrainte de non-biais. Avec un multiplicateur de Lagrange $\mu$, ils sont solution du système linéaire :

$$\sum_{j=1}^{n} \lambda_j\, \gamma(x_i - x_j) + \mu = \gamma(x_i - x_0), \quad i = 1, \dots, n$$

La carte en tête de page est obtenue sur une grille de 151 × 151 points. Les stations proches pèsent plus, et le variogramme décide de combien.

## 3. Incertitude : la variance de krigeage

Le krigeage donne aussi, en chaque point, la variance de l'erreur commise :

$$\sigma_K^2(x_0) = \sum_{i=1}^{n} \lambda_i\, \gamma(x_i - x_0) + \mu$$

![Écart-type de krigeage](figures/D_carte_ecart_type.png)

L'écart-type est faible autour des stations et grandit dans les zones sans mesure : extrémité ouest (Genève), sud du Valais et est des Grisons. Cette carte indique où ajouter une station serait le plus utile. Elle ne dépend que de la position des stations et du variogramme, pas des valeurs mesurées.

## 4. Validation

**Sur des données indépendantes.** Le modèle construit sur les 100 stations d'apprentissage prédit les 367 stations de test :

$$Q^2 = 1 - \frac{\mathrm{MSE}}{\mathrm{Var}(z_{\mathrm{test}})} = 0{,}743$$

**Par validation croisée « leave-one-out ».** On retire chaque station à tour de rôle, on la prédit avec les 99 autres, et on compare à la valeur mesurée.

![Validation croisée](figures/E_validation_croisee.png)

| Indicateur | Valeur | Valeur idéale |
|---|---|---|
| Erreur moyenne | -2,1 | 0 (pas de biais) |
| RMSE | 70,5 | aussi petite que possible |
| Q² | 0,634 | 1 |
| Moyenne des erreurs standardisées | -0,02 | 0 |
| Moyenne des carrés des erreurs standardisées | 0,98 | 1 |

L'erreur standardisée d'une station est son erreur divisée par l'écart-type de krigeage $\sigma_K$. Ces erreurs suivent à peu près une loi normale centrée réduite. Le krigeage ne se trompe donc pas seulement peu : il **sait de combien il risque de se tromper**. Les plus grosses erreurs sont isolées (quelques pics de pluie locaux) et ne forment pas de zone systématiquement mal prédite.

## 5. Réduction du réseau à 45 stations

Contrainte budgétaire : garder 45 stations parmi les 467. Trois stratégies de remplissage de l'espace sont comparées :
- a) 10 000 tirages aléatoires, en gardant celui qui **maximise la distance minimale** entre stations ;
- b) l'algorithme **WSP**, qui retire les stations trop proches d'un rayon choisi automatiquement ;
- c) le **coffee-house design** : on ajoute à chaque étape la station la plus éloignée de celles déjà retenues.

Chaque réseau est évalué sur les 422 stations qu'il n'utilise pas.

![Comparaison des réseaux](figures/F_comparaison_reseaux.png)

![Q² selon le réseau](figures/G_scores_reseaux.png)

| Réseau | MSE (test) | Q² |
|---|---|---|
| 100 stations (référence) | 3 175 | **0,743** |
| 45 stations, maximisation de la distance minimale | 6 444 | 0,483 |
| 45 stations, WSP | 4 812 | 0,617 |
| 45 stations, coffee-house | 4 185 | **0,656** |

Le coffee-house design répartit les 45 stations de façon régulière. L'écart-type de krigeage moyen sur la Suisse passe seulement de 64 à 71 (+11 %), alors que le réseau compte plus de deux fois moins de stations. La carte de pluie garde les mêmes grandes zones, avec moins de détails locaux.

## Limites et pistes

- Le variogramme est estimé une fois sur les 100 stations et gardé pour les 45 : il serait plus rigoureux de le ré-estimer pour chaque réseau.
- Les trois stratégies ne regardent que la position des stations. On pourrait choisir directement les stations qui minimisent la variance de krigeage intégrée sur le territoire.
- L'altitude, disponible dans les données, pourrait servir de variable explicative (krigeage avec dérive externe).

## Reproduire l'analyse

```r
install.packages(c("geoR", "DiceDesign", "FNN", "sp"))
source("krigeage_suisse.R")   # lancer depuis le dossier du projet
```

Les figures sont créées dans `figures/` et les tableaux dans `resultats/` (exécution en une vingtaine de secondes).

## Structure

```
├── krigeage_suisse.R            script complet de l'analyse
├── figures/                     cartes, variogrammes, graphiques de validation
└── resultats/
    ├── synthese.csv             comparaison des réseaux
    └── validation_croisee.csv   indicateurs de validation croisée
```

## Auteur

Islahoudine Ahamada, Master Mathématiques appliquées, Université Côte d'Azur · [LinkedIn](https://www.linkedin.com/in/ahamada-islahoudine-979ab328a/)
