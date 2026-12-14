# R/e3_lines.jointdata.R - Personne 3 : lines.jointdata
# lines() AJOUTE des trajectoires à un graphique déjà ouvert par plot().
# mode = "statut" : censurés en gris (plot), puis décédés en rouge (lines),
#                   pour voir si les trajectoires des décédés sont plus hautes.
# mode = "echantillon" : tous les sujets en gris, puis 'size' sujets tirés
#                   avec sample.jointdata (parmi ceux qui ont au moins
#                   min_mesures mesures) surlignés, une couleur par sujet.
# Graphique en base R, appelable dans renderPlot(). Renvoie invisible(NULL).

e3_lines.jointdata <- function(data = heart.valve.jd, Y.col = "log.lvmi",
                               mode = c("statut", "echantillon"),
                               size = 5, seed = 1, min_mesures = 3,
                               statut_col = "status") {
  mode <- match.arg(mode)
  id <- data$subj.col
  y <- data$longitudinal[[Y.col]]
  lim_y <- range(y, na.rm = TRUE)
  lim_x <- range(data$longitudinal[[data$time.col]])

  if (mode == "statut") {
    ids_evt  <- data$survival[[id]][data$survival[[statut_col]] == 1]
    ids_cens <- data$survival[[id]][data$survival[[statut_col]] == 0]
    plot(subset(data, ids_cens), Y.col = Y.col, col = "grey75",
         xlim = lim_x, ylim = lim_y,
         main = "Décédés (rouge) et censurés (gris)", xlab = "Temps (années)")
    lines(subset(data, ids_evt), Y.col = Y.col, col = "red", lwd = 1.5)
    graphics::legend("topright", bty = "n", lwd = 3,
                     col = c("grey60", "red"),
                     legend = c(sprintf("censurés (n = %d)", length(ids_cens)),
                                sprintf("décédés (n = %d)", length(ids_evt))))
  } else {
    plot(data, Y.col = Y.col, col = "grey85", xlim = lim_x, ylim = lim_y,
         main = sprintf("%d sujets tirés parmi ceux qui ont au moins %d mesures (graine %d)",
                        size, min_mesures, seed),
         xlab = "Temps (années)")
    # Un sujet à une seule mesure n'a pas de ligne : on tire parmi les sujets
    # qui ont au moins min_mesures mesures (subset puis sample.jointdata).
    n_i <- table(data$longitudinal[[id]][!is.na(y)])
    eligibles <- as.numeric(names(n_i)[n_i >= min_mesures])
    set.seed(seed)
    ech <- sample.jointdata(subset(data, eligibles), size = size)
    couleurs <- grDevices::hcl.colors(size, "Dark 3")
    for (k in seq_along(ech$subject)) {
      lines(subset(ech, ech$subject[k]), Y.col = Y.col, col = couleurs[k], lwd = 2.5)
    }
    graphics::legend("topright", bty = "n", lwd = 2.5, col = couleurs,
                     legend = paste("sujet", ech$subject), cex = 0.8)
  }
  invisible(NULL)
}

# Exemple d'appel :
# e3_lines.jointdata(heart.valve.jd, mode = "statut")
# e3_lines.jointdata(heart.valve.jd, mode = "echantillon", size = 5, seed = 1)
