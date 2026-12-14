# R/e3_summary.jointdata.R - Personne 2 : summary.jointdata
# summary() d'un objet jointdata renvoie une liste à 5 éléments : nombre de
# sujets, variables longitudinales (nom et classe), nombre d'événements et de
# censures, covariables de base (nom et classe), et temps de mesure (listés
# seulement si l'étude est équilibrée avec au plus 20 temps distincts).
# Renvoie list(objet, tableau, interpretation, temps).

e3_summary.jointdata <- function(data = heart.valve.jd) {
  debut <- proc.time()[["elapsed"]]
  s <- summary(data)

  # Colonne de statut = colonne 0/1 du bloc survie (hors identifiant).
  # Ne pas supposer sa position : UniqueVariables() range les colonnes
  # par ordre alphabétique, pas dans l'ordre demandé.
  sv <- data$survival
  est_01 <- vapply(sv, function(x) all(x %in% c(0, 1)), logical(1))
  statut <- names(sv)[est_01 & names(sv) != data$subj.col][1]
  n_evt  <- sum(sv[[statut]] == 1)
  n_cens <- sum(sv[[statut]] == 0)
  tableau <- data.frame(
    element = c("sujets", "variables longitudinales", "événements",
                "censures", "covariables de base", "temps de mesure"),
    contenu = c(
      as.character(length(data$subject)),
      if (is.data.frame(s$longitudinal)) paste(rownames(s$longitudinal), "(", s$longitudinal[, 1], ")", collapse = ", ") else "aucune",
      as.character(n_evt), as.character(n_cens),
      if (is.data.frame(s$baseline)) paste(rownames(s$baseline), "(", s$baseline[, 1], ")", collapse = ", ") else "aucune",
      paste(s$times, collapse = ", ")),
    stringsAsFactors = FALSE)

  txt <- c(
    sprintf("%d sujets, %d mesures longitudinales (dont %d manquantes) ; %d événements (%.1f %%) et %d censures (statut lu dans la colonne '%s').",
            length(data$subject), nrow(data$longitudinal),
            sum(is.na(data$longitudinal[, 3])), n_evt,
            100 * n_evt / max(1, n_evt + n_cens), n_cens, statut),
    sprintf("Temps : %s", paste(s$times, collapse = ", ")),
    "Vérifier les classes : un facteur (ex. hs) donnera un coefficient par modalité non référence dans joint().")

  list(objet = s,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_summary.jointdata(heart.valve.jd); res$tableau
