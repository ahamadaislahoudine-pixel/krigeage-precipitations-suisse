################################################################################
# Krigeage des précipitations en Suisse et réduction optimale du réseau
#
# Auteur : Islahoudine Ahamada
# Master 1 Mathématiques Ingénierie - Université Côte d'Azur - 2026
# Sujet : atelier de B. Iooss (inspiré du Manuel d'analyse spatiale de l'INSEE,
#         chapitre 5, J.-M. Floch)
#
# Données : jeu SIC du package geoR (pluie du 8 mai 1986, 467 stations)
#   - sic.100 : 100 stations d'apprentissage
#   - sic.367 : 367 stations de test
#   - sic.all : les 467 stations
#
# Utilisation : lancer le script depuis le dossier du projet.
#   Les figures sont enregistrées dans figures/ et les résultats dans resultats/.
################################################################################

# ---- 0. Préparation ----------------------------------------------------------

paquets <- c("geoR", "DiceDesign", "FNN")
a_installer <- paquets[!paquets %in% rownames(installed.packages())]
if (length(a_installer) > 0) install.packages(a_installer)

suppressPackageStartupMessages({
  library(geoR)
  library(DiceDesign)
  library(FNN)
})

set.seed(2026)                       # résultats reproductibles
dir.create("figures", showWarnings = FALSE)
dir.create("resultats", showWarnings = FALSE)

# Enregistre un graphique en PNG
sauver_png <- function(nom, code, largeur = 1000, hauteur = 700) {
  png(file.path("figures", nom), width = largeur, height = hauteur, res = 120)
  on.exit(dev.off())
  code
}

palette_pluie <- colorRampPalette(c("blue", "lightblue", "orange", "red"))
grille <- expand.grid(seq(0, 350, length.out = 51), seq(0, 220, length.out = 51))

# Paramètres du variogramme sphérique retenu (palier, portée)
params_carte <- c(15000, 50)

# Sépare sic.all en stations retenues (sel) et stations restantes (reste)
separer <- function(indices) {
  creer <- function(idx) {
    g <- sic.all
    g$coords <- sic.all$coords[idx, ]
    g$data <- sic.all$data[idx]
    g$covariate <- sic.all$covariate[idx, , drop = FALSE]
    class(g) <- "geodata"
    g
  }
  list(sel = creer(indices), reste = creer(-indices))
}

# Krigeage ordinaire sur la grille : carte des estimations et de la variance
cartes_krigeage <- function(donnees, prefixe, params = params_carte) {
  kc <- krige.conv(donnees, loc = grille,
                   krige = krige.control(cov.model = "spherical", cov.pars = params),
                   output = output.control(messages = FALSE))
  sauver_png(paste0(prefixe, "_cartes.png"), {
    par(mfrow = c(1, 2))
    image(kc, loc = grille, col = palette_pluie(20), borders = sic.borders,
          xlab = "Coord X", ylab = "Coord Y", main = "Estimation")
    image(kc, kc$krige.var, loc = grille, col = palette_pluie(20),
          borders = sic.borders, xlab = "Coord X", ylab = "Coord Y",
          main = "Variance de krigeage")
  }, largeur = 1400, hauteur = 600)
}

# Prédit sur l'apprentissage et le test, trace observé/prédit, renvoie MSE et Q2
valider <- function(appr, test, prefixe, params = params_carte) {
  ctrl <- krige.control(cov.model = "spherical", cov.pars = params)
  sortie <- output.control(messages = FALSE)
  pred_appr <- krige.conv(appr, loc = appr$coords, krige = ctrl, output = sortie)$predict
  pred_test <- krige.conv(appr, loc = test$coords, krige = ctrl, output = sortie)$predict
  sauver_png(paste0(prefixe, "_validation.png"), {
    par(mfrow = c(1, 2))
    plot(appr$data, pred_appr, xlab = "Observé", ylab = "Prédit", main = "Apprentissage")
    abline(0, 1, col = "red")
    plot(test$data, pred_test, xlab = "Observé", ylab = "Prédit", main = "Test")
    abline(0, 1, col = "red")
  }, largeur = 1200, hauteur = 600)
  mse <- mean((test$data - pred_test)^2)
  c(MSE = mse, Q2 = 1 - mse / var(test$data))
}

# Carte des stations retenues (rouge) parmi toutes les stations (noir)
carte_stations <- function(sel, nom) {
  sauver_png(nom, {
    plot(sic.all$coords, pch = 20, col = "grey40", asp = 1,
         xlab = "Coord X", ylab = "Coord Y", main = "Stations retenues (rouge)")
    polygon(sic.borders)
    points(sel$coords, pch = 19, col = "red")
  })
}

# ---- 1. Visualisation des données --------------------------------------------

print(summary(sic.all))

sauver_png("01_stations.png", {
  points(sic.100, borders = sic.borders, col = "green")
  points(sic.367, borders = sic.borders, col = "red", add = TRUE)
})
sauver_png("02_description_sic100.png",
           plot.geodata(sic.100, borders = sic.borders),
           largeur = 1000, hauteur = 1000)

# ---- 2. Analyse variographique -----------------------------------------------

vario_nuee   <- variog(sic.100, option = "cloud", messages = FALSE)
vario_classe <- variog(sic.100, bin.cloud = TRUE, messages = FALSE)
vario_lisse  <- variog(sic.100, option = "smooth", band = 10, messages = FALSE)
vario_bin    <- variog(sic.100, messages = FALSE)

sauver_png("03_variogrammes.png", {
  par(mfrow = c(2, 2))
  plot(vario_nuee, main = "Nuée variographique")
  plot(vario_classe, bin.cloud = TRUE, main = "Nuée par classes")
  plot(vario_lisse, main = "Variogramme lissé", ylim = c(0, 25000), xlim = c(0, 300))
  plot(vario_bin, main = "Variogramme discrétisé", ylim = c(0, 25000), xlim = c(0, 300))
}, largeur = 1200, hauteur = 1000)

# Variogrammes directionnels (0°, 45°, 90°, 135°) : test d'isotropie
sauver_png("04_variogrammes_directionnels.png",
           plot(variog4(sic.100, messages = FALSE), same = FALSE),
           largeur = 1200, hauteur = 1000)

# ---- 3. Ajustement des modèles de variogramme (moindres carrés pondérés) -----

vario_exp_bin <- variog(sic.100, option = "bin", messages = FALSE)
fit_sphe <- variofit(vario_exp_bin, cov.model = "spherical",
                     ini.cov.pars = c(15000, 100), weights = "npairs", messages = FALSE)
fit_expo <- variofit(vario_exp_bin, cov.model = "exponential",
                     ini.cov.pars = c(15000, 100), weights = "npairs", messages = FALSE)

ajustements <- data.frame(
  modele = c("Sphérique", "Exponentiel"),
  palier = c(fit_sphe$cov.pars[1], fit_expo$cov.pars[1]),
  parametre_portee = c(fit_sphe$cov.pars[2], fit_expo$cov.pars[2]),
  critere_WLS = c(fit_sphe$value, fit_expo$value)
)
print(ajustements)

sauver_png("05_ajustement_variogramme.png", {
  par(mfrow = c(1, 2))
  plot(vario_exp_bin, main = "Modèle sphérique")
  lines(fit_sphe, col = "blue", lwd = 2)
  plot(vario_exp_bin, main = "Modèle exponentiel")
  lines(fit_expo, col = "blue", lwd = 2)
}, largeur = 1200, hauteur = 600)

# ---- 4. Krigeage ordinaire avec 100 stations ---------------------------------

cartes_krigeage(sic.100, "06_krigeage_100")
# Validation sur les 367 stations de test (portée 70, comme dans le rapport)
score_100 <- valider(sic.100, sic.367, "07_krigeage_100", params = c(15000, 70))
print(score_100)

# ---- 5. Réduction du réseau à 45 stations ------------------------------------

n_stations <- 45
n_total <- nrow(sic.all$coords)

# a) Tirages aléatoires : on garde celui qui maximise la distance minimale
n_tirages <- 1e4
meilleur_critere <- 0
for (i in seq_len(n_tirages)) {
  tirage <- sample(n_total, n_stations)
  # mindist ramène les points dans [0,1]^2 et le signale : avertissement sans gravité
  critere <- suppressWarnings(mindist(sic.all$coords[tirage, ]))
  if (critere > meilleur_critere) {
    meilleur_critere <- critere
    sel_a <- tirage
  }
}

# b) Algorithme WSP : recherche automatique du rayon donnant 45 stations.
#    Le nombre de stations ne diminue pas toujours régulièrement avec le rayon :
#    on teste une grille de rayons et on garde le plus grand qui donne 45 stations
#    (stations les plus espacées possible).
nb_wsp <- function(r) nrow(wspDesign(sic.all$coords, dmin = r, init = "center")$design)
rayons <- seq(15, 40, by = 0.5)
rayons_ok <- rayons[sapply(rayons, nb_wsp) == n_stations]
if (length(rayons_ok) == 0) stop("WSP : aucun rayon testé ne donne 45 stations")
r <- max(rayons_ok)
cat("Rayon WSP retenu :", r, "\n")
plan_wsp <- wspDesign(sic.all$coords, dmin = r, init = "center")$design
sel_b <- apply(plan_wsp, 1, function(p)
  which(sic.all$coords[, 1] == p[1] & sic.all$coords[, 2] == p[2])[1])

# c) Coffee-house design : on ajoute à chaque fois la station la plus éloignée
#    des stations déjà retenues
sel_c <- sample(n_total, 1)
for (i in 2:n_stations) {
  restantes <- setdiff(seq_len(n_total), sel_c)
  dist_min <- knnx.dist(sic.all$coords[sel_c, , drop = FALSE],
                        sic.all$coords[restantes, ], k = 1)
  sel_c <- c(sel_c, restantes[which.max(dist_min)])
}

# Krigeage et validation pour chaque méthode
methodes <- list("a_mindist" = sel_a, "b_wsp" = sel_b, "c_coffeehouse" = sel_c)
scores <- list()
for (nom in names(methodes)) {
  jeu <- separer(methodes[[nom]])
  carte_stations(jeu$sel, paste0("08_", nom, "_stations.png"))
  cartes_krigeage(jeu$sel, paste0("09_", nom))
  scores[[nom]] <- valider(jeu$sel, jeu$reste, paste0("10_", nom))
}

# ---- 6. Synthèse ---------------------------------------------------------------

synthese <- data.frame(
  methode = c("Krigeage initial (100 stations)",
              "a) Maximisation de mindist (aléatoire)",
              "b) Algorithme WSP",
              "c) Coffee-house design"),
  MSE_test = round(c(score_100["MSE"], sapply(scores, `[`, "MSE")), 2),
  Q2 = round(c(score_100["Q2"], sapply(scores, `[`, "Q2")), 3)
)
print(synthese, row.names = FALSE)
write.csv(synthese, "resultats/synthese.csv", row.names = FALSE)
