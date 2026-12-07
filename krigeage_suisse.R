################################################################################
# Krigeage des précipitations en Suisse et réduction optimale du réseau
#
# Auteur : Islahoudine Ahamada
# Master 1 Mathématiques Ingénierie - Université Côte d'Azur - 2026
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

# ---- 7. Figures de synthèse ----------------------------------------------------
# Graphiques présentés dans le README : structure spatiale, estimation,
# incertitude et validation.

modele <- c(15000, 70)                     # modèle sphérique retenu (palier, portée)
ctrl_modele <- krige.control(cov.model = "spherical", cov.pars = modele)
sans_msg <- output.control(messages = FALSE)
pal_sd <- colorRampPalette(c("white", "khaki1", "orange", "darkred"))

# Krigeage sur toute la grille ; les points hors de Suisse sont mis à NA pour les cartes
# Grille plus fine que celle de la partie 4 (151 x 151) pour des cartes lisibles
gx <- seq(0, 350, length.out = 151); gy <- seq(0, 220, length.out = 151)
grille_fine <- expand.grid(gx, gy)
dedans <- sp::point.in.polygon(grille_fine[, 1], grille_fine[, 2],
                               sic.borders[, 1], sic.borders[, 2]) > 0
krige_grille <- function(donnees) {
  kc <- krige.conv(donnees, loc = grille_fine, krige = ctrl_modele, output = sans_msg)
  list(pred = matrix(ifelse(dedans, kc$predict, NA), 151, 151),
       sd = matrix(ifelse(dedans, sqrt(kc$krige.var), NA), 151, 151))
}

# Carte : image + isolignes + frontière + stations
carte <- function(z, stations, titre, pal, zlim = range(z, na.rm = TRUE), iso = TRUE) {
  image(gx, gy, z, col = pal(30), zlim = zlim, asp = 1, xlab = "X (km)", ylab = "Y (km)",
        main = titre)
  if (iso) contour(gx, gy, z, add = TRUE, col = "grey25", labcex = 0.6, nlevels = 8)
  polygon(sic.borders, border = "grey20", lwd = 1.5)
  points(stations$coords, pch = 21, bg = "white", cex = 0.7)
}

# Légende en barre de couleur à droite
barre <- function(pal, zlim, titre) {
  par(mar = c(5, 0.5, 3, 4))
  z <- seq(zlim[1], zlim[2], length.out = 30)
  image(1, z, matrix(z, nrow = 1), col = pal(30), axes = FALSE, xlab = "", ylab = "")
  axis(4, las = 1, cex.axis = 0.8); mtext(titre, side = 3, line = 0.5, cex = 0.75)
}

# 7.1 Les 467 stations, colorées par la pluie mesurée
sauver_png("A_carte_stations.png", {
  par(mar = c(4, 4, 3, 11), xpd = TRUE)
  niveaux <- cut(sic.all$data, breaks = c(-1, 50, 100, 150, 200, 300, 600))
  couleurs <- palette_pluie(6)[niveaux]
  test <- !(paste(sic.all$coords[, 1], sic.all$coords[, 2]) %in%
              paste(sic.100$coords[, 1], sic.100$coords[, 2]))
  plot(sic.all$coords, type = "n", asp = 1, xlab = "X (km)", ylab = "Y (km)",
       main = "Les 467 stations et la pluie du 8 mai 1986")
  polygon(sic.borders, col = "grey97", border = "grey40")
  points(sic.all$coords[test, ], pch = 21, bg = couleurs[test], cex = 1)
  points(sic.all$coords[!test, ], pch = 24, bg = couleurs[!test], cex = 1.3)
  legend("topright", inset = c(-0.25, 0), title = "pluie (1/10 mm)",
         legend = c("0 à 50", "50 à 100", "100 à 150", "150 à 200", "200 à 300", "> 300"),
         pt.bg = palette_pluie(6), pch = 21, cex = 0.8, bty = "n")
  legend("right", inset = c(-0.2, 0), title = "stations", legend = c("apprentissage (100)", "test (367)"),
         pch = c(24, 21), cex = 0.8, bty = "n")
}, largeur = 1400, hauteur = 850)

# 7.2 Variogramme expérimental et modèles ajustés
sauver_png("B_variogramme_modeles.png", {
  par(mar = c(4.5, 4.5, 3, 1))
  taille <- 0.6 + 2 * vario_exp_bin$n / max(vario_exp_bin$n)   # taille ∝ nombre de paires
  plot(vario_exp_bin$u, vario_exp_bin$v, pch = 21, bg = "grey70", cex = taille,
       xlim = c(0, max(vario_exp_bin$u)), ylim = c(0, 25000),
       xlab = "distance h (km)", ylab = expression(hat(gamma)(h)),
       main = "Variogramme expérimental et modèles ajustés (moindres carrés pondérés)")
  lines(fit_sphe, col = "#2166ac", lwd = 2.5)
  lines(fit_expo, col = "#d6604d", lwd = 2.5, lty = 2)
  palier <- fit_sphe$nugget + fit_sphe$cov.pars[1]
  abline(h = palier, col = "grey50", lty = 3)
  segments(fit_sphe$cov.pars[2], 0, fit_sphe$cov.pars[2], palier, col = "grey50", lty = 3)
  text(fit_sphe$cov.pars[2], 800, sprintf("portée a = %.0f km", fit_sphe$cov.pars[2]),
       pos = 4, cex = 0.85)
  text(max(vario_exp_bin$u) * 0.75, palier, sprintf("palier = %.0f", palier), pos = 3, cex = 0.85)
  legend("bottomright", bty = "n", cex = 0.85,
         legend = c(sprintf("sphérique : palier %.0f, portée %.0f km, critère %.2e",
                            fit_sphe$cov.pars[1], fit_sphe$cov.pars[2], fit_sphe$value),
                    sprintf("exponentiel : palier %.0f, portée pratique %.0f km, critère %.2e",
                            fit_expo$cov.pars[1], 3 * fit_expo$cov.pars[2], fit_expo$value),
                    "taille des points : nombre de paires"),
         col = c("#2166ac", "#d6604d", NA), lty = c(1, 2, NA), lwd = 2.5)
}, largeur = 1300, hauteur = 800)

# 7.3 et 7.4 Carte de krigeage et carte de l'écart-type de krigeage (100 stations)
k100 <- krige_grille(sic.100)
sauver_png("C_carte_krigeage.png", {
  layout(matrix(1:2, 1), widths = c(6, 1)); par(mar = c(5, 4, 3, 1))
  carte(k100$pred, sic.100, "Pluie estimée par krigeage ordinaire (100 stations)", palette_pluie)
  barre(palette_pluie, range(k100$pred, na.rm = TRUE), "1/10 mm")
}, largeur = 1250, hauteur = 800)
sauver_png("D_carte_ecart_type.png", {
  layout(matrix(1:2, 1), widths = c(6, 1)); par(mar = c(5, 4, 3, 1))
  carte(k100$sd, sic.100, "Incertitude : écart-type de krigeage (100 stations)", pal_sd)
  barre(pal_sd, range(k100$sd, na.rm = TRUE), "1/10 mm")
}, largeur = 1250, hauteur = 800)

# 7.5 Validation croisée « leave-one-out » sur les 100 stations
xv <- xvalid(sic.100, model = krige.control(cov.model = "spherical", cov.pars = modele),
             messages = FALSE)
err <- xv$error                     # données - prédiction
err_std <- xv$std.error             # erreur / écart-type de krigeage
stats_xv <- c(ME = mean(err), RMSE = sqrt(mean(err^2)),
              Q2 = 1 - mean(err^2) / var(sic.100$data),
              moy_err_std = mean(err_std), moy_err_std2 = mean(err_std^2))
print(round(stats_xv, 3))
write.csv(data.frame(indicateur = names(stats_xv), valeur = round(stats_xv, 3)),
          "resultats/validation_croisee.csv", row.names = FALSE)

sauver_png("E_validation_croisee.png", {
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
  plot(xv$data, xv$predicted, pch = 21, bg = "grey70", asp = 1,
       xlab = "pluie observée", ylab = "pluie prédite (station retirée)",
       main = sub("\\.", ",", sprintf("Observé / prédit (Q² = %.2f)", stats_xv["Q2"])))
  abline(0, 1, col = "red", lwd = 2)
  hist(err_std, breaks = 15, freq = FALSE, col = "grey85", border = "white",
       xlab = "erreur / écart-type de krigeage", ylab = "densité",
       main = "Erreurs standardisées")
  curve(dnorm(x), add = TRUE, col = "#2166ac", lwd = 2)
  legend("topright", bty = "n", cex = 0.85, lty = 1, col = "#2166ac", lwd = 2,
         legend = sub("\\.", ",", c("loi N(0, 1)", sprintf("moyenne %.2f", stats_xv["moy_err_std"]),
                    sprintf("moyenne des carrés %.2f", stats_xv["moy_err_std2"]))))
  plot(sic.100$coords, type = "n", asp = 1, xlab = "X (km)", ylab = "Y (km)",
       main = "Erreurs dans l'espace")
  polygon(sic.borders, col = "grey97", border = "grey40")
  points(sic.100$coords, pch = 21, cex = 0.5 + 2.5 * abs(err) / max(abs(err)),
         bg = ifelse(err > 0, "#d6604d", "#2166ac"))
  legend("topright", bty = "n", cex = 0.8, pt.bg = c("#d6604d", "#2166ac"), pch = 21,
         legend = c("sous-estimée", "surestimée"))
}, largeur = 1600, hauteur = 600)

# 7.6 Réseau de 100 stations contre réseau optimisé de 45 stations (coffee-house)
jeu_c <- separer(sel_c)
k45 <- krige_grille(jeu_c$sel)
lim_pred <- range(c(k100$pred, k45$pred), na.rm = TRUE)
lim_sd <- range(c(k100$sd, k45$sd), na.rm = TRUE)
sauver_png("F_comparaison_reseaux.png", {
  layout(matrix(1:6, 2, byrow = TRUE), widths = c(5, 5, 1))
  par(mar = c(4.5, 4, 3, 1))
  carte(k100$pred, sic.100, "Estimation, 100 stations", palette_pluie, lim_pred, FALSE)
  carte(k45$pred, jeu_c$sel, "Estimation, 45 stations (coffee-house)", palette_pluie, lim_pred, FALSE)
  barre(palette_pluie, lim_pred, "pluie")
  par(mar = c(4.5, 4, 3, 1))
  carte(k100$sd, sic.100, "Écart-type de krigeage, 100 stations", pal_sd, lim_sd, FALSE)
  carte(k45$sd, jeu_c$sel, "Écart-type de krigeage, 45 stations", pal_sd, lim_sd, FALSE)
  barre(pal_sd, lim_sd, "écart-type")
}, largeur = 1500, hauteur = 1000)

sauver_png("G_scores_reseaux.png", {
  par(mar = c(4.5, 15, 3, 2))
  q2 <- rev(synthese$Q2)
  noms <- rev(c("100 stations (référence)", "45 stations : mindist", "45 stations : WSP",
                "45 stations : coffee-house"))
  b <- barplot(q2, names.arg = noms, horiz = TRUE, las = 1, xlim = c(0, 0.85),
               col = rev(c("grey40", "#d6604d", "#f4a582", "#2166ac")), border = NA,
               xlab = "Q² sur les stations de test", main = "Qualité de la carte selon le réseau")
  text(q2, b, sub("\\.", ",", sprintf("%.3f", q2)), pos = 4, cex = 0.9)
}, largeur = 1100, hauteur = 550)

cat("Écart-type moyen sur la Suisse : 100 stations =",
    round(mean(k100$sd, na.rm = TRUE)), "; 45 stations =",
    round(mean(k45$sd, na.rm = TRUE)), "\n")
