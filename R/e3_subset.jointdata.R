# R/e3_subset.jointdata.R - Personne 2 : subset.jointdata
# subset(x, subj.subset) garde les sujets dont l'identifiant est dans
# subj.subset, dans les TROIS blocs (longitudinal, survie, base) à la fois :
# l'objet reste cohérent, ce qu'un simple filtre sur un data.frame ne garantit pas.
# Exemple : séparer les patients décédés (status = 1) et censurés (status = 0)
# pour comparer leurs mesures.
# Renvoie list(objet, tableau, interpretation, temps).

e3_subset.jointdata <- function(data = heart.valve.jd,
                                statut_col = "status",
                                Y.col = "log.lvmi") {
  debut <- proc.time()[["elapsed"]]
  id <- data$subj.col
  ids_evt  <- data$survival[[id]][data$survival[[statut_col]] == 1]
  ids_cens <- data$survival[[id]][data$survival[[statut_col]] == 0]
  jd_evt  <- subset(data, ids_evt)
  jd_cens <- subset(data, ids_cens)

  resume <- function(jd, nom) {
    y <- jd$longitudinal[[Y.col]]
    n_i <- table(jd$longitudinal[[id]])
    data.frame(groupe = nom,
               sujets = length(jd$subject),
               mesures = sum(!is.na(y)),
               mesures_par_sujet = round(mean(n_i), 2),
               moyenne_Y = round(mean(y, na.rm = TRUE), 3),
               moyenne_derniere_mesure = round(mean(tapply(
                 y[order(jd$longitudinal[[data$time.col]])],
                 jd$longitudinal[[id]][order(jd$longitudinal[[data$time.col]])],
                 function(v) utils::tail(v[!is.na(v)], 1))), 3),
               stringsAsFactors = FALSE)
  }
  tableau <- rbind(resume(jd_evt, "événement (status = 1)"),
                   resume(jd_cens, "censuré (status = 0)"),
                   resume(data, "tous"))

  txt <- c(
    sprintf("%d sujets avec événement et %d censurés ; les deux sous-objets restent de classe '%s'.",
            tableau$sujets[1], tableau$sujets[2], class(jd_evt)[1]),
    sprintf("Moyenne de %s : %.3f chez les sujets avec événement contre %.3f chez les censurés (dernière mesure : %.3f contre %.3f).",
            Y.col, tableau$moyenne_Y[1], tableau$moyenne_Y[2],
            tableau$moyenne_derniere_mesure[1], tableau$moyenne_derniere_mesure[2]),
    sprintf("Les sujets avec événement ont %.2f mesures en moyenne contre %.2f : ils sortent plus tôt de l'étude.",
            tableau$mesures_par_sujet[1], tableau$mesures_par_sujet[2]),
    "subj.subset doit contenir des identifiants uniques (pas de doublons).")

  list(objet = list(evenement = jd_evt, censure = jd_cens),
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_subset.jointdata(heart.valve.jd); res$tableau
