# R/e3_plot.vargm.R - Personne 3 : plot.vargm
# Trace le variogramme empirique (objet "vargm" renvoyé par variogram()).
# Axe x : u = écart de temps entre deux mesures d'un même sujet ;
# axe y : v = demi-carré de leur différence. Avec points = TRUE : nuage des
# (u, v), moyenne par classe de u (10 classes) et ligne horizontale sigma2
# (variance totale, estimée sur des paires de sujets DIFFÉRENTS).
# points = FALSE : seulement la courbe moyenne, sigma2 (trait plein) et les
# min / max de la courbe (pointillés) : plus lisible.
# Graphique en base R, appelable dans renderPlot(). Renvoie invisible(NULL).

e3_plot.vargm <- function(vgm = heart.vgm, points = FALSE, smooth = FALSE,
                          follow.time = NULL, ylim = NULL,
                          main = "Variogramme empirique des résidus de log(LVMI)") {
  if (is.null(ylim)) ylim <- c(0, 1.2 * max(vgm$sigma2, 0.01))
  plot(vgm, points = points, smooth = smooth, follow.time = follow.time,
       ylim = ylim, main = main)
  if (points) {
    graphics::legend("topleft", bty = "o", bg = "white", lty = 1, lwd = c(1.3, 1.3),
                     legend = c("moyenne de v par classe de u",
                                sprintf("variance totale sigma2 = %.3f", vgm$sigma2)))
  } else {
    graphics::legend("topleft", bty = "n", lty = c(1, 1, 2), lwd = c(1, 2, 1),
                     legend = c("moyenne de v par classe de u",
                                sprintf("variance totale sigma2 = %.3f", vgm$sigma2),
                                "minimum et maximum de la courbe"))
  }
  invisible(NULL)
}

# Exemple d'appel :
# e3_plot.vargm(heart.vgm, points = FALSE)
