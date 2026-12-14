# R/e3_points.jointdata.R - Personne 3 : points.jointdata
# points() AJOUTE les mesures (un point par visite) à un graphique déjà ouvert.
# Ici : toutes les trajectoires en gris, puis, pour quelques sujets tirés au
# hasard, leurs lignes (lines) et leurs points de mesure (points), ce qui
# montre que les visites ont lieu à des temps irréguliers et en nombre variable.
# Graphique en base R, appelable dans renderPlot(). Renvoie invisible(NULL).

e3_points.jointdata <- function(data = heart.valve.jd, Y.col = "log.lvmi",
                                size = 4, seed = 7) {
  plot(data, Y.col = Y.col, col = "grey85",
       main = "Mesures observées : temps irréguliers, nombre variable",
       xlab = "Temps (années)")
  set.seed(seed)
  ech <- sample.jointdata(data, size = size)
  couleurs <- grDevices::hcl.colors(size, "Dark 3")
  formes <- c(15:18, 0:6)[seq_len(size)]
  n_mes <- integer(0)
  for (k in seq_along(ech$subject)) {
    sk <- subset(ech, ech$subject[k])
    lines(sk, Y.col = Y.col, col = couleurs[k], lwd = 1.5, lty = 2)
    points(sk, Y.col = Y.col, col = couleurs[k], pch = formes[k], cex = 1.4)
    n_mes[k] <- sum(!is.na(sk$longitudinal[[Y.col]]))
  }
  graphics::legend("topright", bty = "n", col = couleurs, pch = formes,
                   legend = sprintf("sujet %s : %d mesure(s)", ech$subject, n_mes),
                   cex = 0.8)
  invisible(NULL)
}

# Exemple d'appel :
# e3_points.jointdata(heart.valve.jd, size = 4, seed = 7)
