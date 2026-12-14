# R/e3_plot.jointdata.R - Personne 3 : plot.jointdata
# Trace les trajectoires individuelles ("spaghetti plot") d'une variable
# longitudinale : une ligne par sujet. Option : tendance moyenne lissée
# (lowess) en rouge. Limite de joineR : l'axe des y s'appelle toujours
# "value" (ylab est fixé dans le code ; le passer en argument provoque une
# erreur "matched by multiple actual arguments").
# Graphique en base R, appelable dans renderPlot(). Renvoie invisible(NULL).

e3_plot.jointdata <- function(data = heart.valve.jd, Y.col = "log.lvmi",
                              col = "grey60", lissage = TRUE,
                              main = "Trajectoires individuelles de log(LVMI)",
                              xlab = "Temps depuis la chirurgie (années)") {
  plot(data, Y.col = Y.col, col = col, main = main, xlab = xlab)
  if (lissage) {
    t <- data$longitudinal[[data$time.col]]
    y <- data$longitudinal[[Y.col]]
    ok <- !is.na(y)
    graphics::lines(stats::lowess(t[ok], y[ok], f = 0.5), col = "red", lwd = 3)
    graphics::legend("topright", legend = c("un sujet", "tendance moyenne (lowess)"),
                     col = c(col, "red"), lwd = c(1, 3), bty = "n")
  }
  invisible(NULL)
}

# Exemple d'appel (dans Shiny : output$traj <- renderPlot(e3_plot.jointdata())) :
# e3_plot.jointdata(heart.valve.jd, Y.col = "log.lvmi")
