# R/e3_summarybal.R - Personne 2 : summarybal
# Pour des données équilibrées (format large), summarybal() donne la moyenne
# et la variance de la réponse à chaque temps, et la matrice de corrélation
# entre temps. On ajoute le nombre de mesures observées par temps (et par
# groupe de traitement) pour lire les sorties d'étude.
# Données : mental (semaines 0, 1, 2, 4, 6, 8 ; score élevé = état plus grave).
# Vérifié sur joineR 1.2.9 : 150 patients et treat codé 1, 2, 3 (50 par
# groupe), alors que l'aide ?mental annonce 100 patients et treat 0 / 1.
# Renvoie list(objet, tableau, interpretation, temps).

e3_summarybal <- function(data = joineR::mental,
                          Y.col = 2:7,
                          times = c(0, 1, 2, 4, 6, 8),
                          groupe = "treat",
                          use = "pairwise.complete.obs") {
  debut <- proc.time()[["elapsed"]]
  res <- summarybal(data, Y.col = Y.col, times = times, use = use, na.rm = TRUE)

  n_obs <- colSums(!is.na(data[, Y.col]))
  tableau <- data.frame(temps = times,
                        n_observes = unname(n_obs),
                        pct_manquant = round(100 * (1 - unname(n_obs) / nrow(data)), 1),
                        moyenne = round(res$mean.vect[, 2], 2),
                        variance = round(unname(res$variance), 2))

  par_groupe <- NULL
  if (!is.null(groupe) && groupe %in% names(data)) {
    niveaux <- sort(unique(data[[groupe]]))
    par_groupe <- lapply(niveaux, function(g) {
      sub <- data[data[[groupe]] == g, ]
      r <- summarybal(sub, Y.col = Y.col, times = times, use = use, na.rm = TRUE)
      data.frame(temps = times, n = unname(colSums(!is.na(sub[, Y.col]))),
                 moyenne = round(r$mean.vect[, 2], 2))
    })
    names(par_groupe) <- paste0(groupe, "=", niveaux)
    for (g in names(par_groupe)) {
      tableau[[paste0("moy_", g)]] <- par_groupe[[g]]$moyenne
      tableau[[paste0("n_", g)]] <- par_groupe[[g]]$n
    }
  }

  cm <- res$cor.mtx
  txt <- c(
    sprintf("Moyenne du score : %.1f à t = %s, %.1f à t = %s ; variance de %.1f à %.1f.",
            tableau$moyenne[1], times[1], tableau$moyenne[length(times)], times[length(times)],
            min(tableau$variance), max(tableau$variance)),
    sprintf("Mesures observées : %d à t = %s, %d à t = %s (%.0f %% manquantes en fin d'étude) : ce sont des sorties d'étude.",
            n_obs[1], times[1], n_obs[length(times)], times[length(times)],
            tableau$pct_manquant[length(times)]),
    sprintf("Corrélation entre temps : %.2f entre les deux premiers temps, %.2f entre le premier et le dernier : %s",
            cm[1, 2], cm[1, ncol(cm)],
            ifelse(cm[1, ncol(cm)] < cm[1, 2],
                   "elle diminue quand l'écart de temps augmente (corrélation sérielle), sans tomber à 0 (effet sujet stable).",
                   "elle ne diminue pas avec l'écart de temps : un effet sujet constant (intercept aléatoire) peut suffire.")),
    "Attention : si les patients qui sortent sont les plus graves (sortie informative), la moyenne des présents baisse artificiellement. C'est la motivation du modèle conjoint.")

  list(objet = list(summarybal = res, par_groupe = par_groupe),
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_summarybal(mental); res$tableau; round(res$objet$summarybal$cor.mtx, 2)
