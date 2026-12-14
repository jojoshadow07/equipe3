# R/e3_jointSE.R - Personne 2 : jointSE()
# Erreurs standards (SE) par bootstrap non paramétrique "par sujet" :
# on tire n sujets avec remise (avec toutes leurs mesures et leur temps de
# survie), on réajuste joint() sur chaque échantillon, et l'écart-type des
# n.boot estimations donne la SE. IC à 95 % = quantiles 2,5 % et 97,5 %
# (méthode des percentiles). p-valeur de Wald = 2 Phi(-|estimation / SE|).
# Le temps de calcul est mesuré et extrapolé à n.boot = 100 et 500.
# Renvoie list(objet, tableau, interpretation, temps).

e3_jointSE <- function(fit = fit.joint, n.boot = 30, seed = 2026,
                       gpt = 3, lgpt = 10, max.it = 200, tol = 0.001) {
  debut <- proc.time()[["elapsed"]]
  set.seed(seed)
  avertissements <- character(0)
  duree <- system.time(
    se <- withCallingHandlers(
      jointSE(fitted = fit, n.boot = n.boot, gpt = gpt, lgpt = lgpt,
              max.it = max.it, tol = tol),
      warning = function(w) {
        avertissements <<- c(avertissements, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
  )[["elapsed"]]

  par_rep <- duree / n.boot
  # Ligne de gamma (premier paramètre d'association)
  g <- se[trimws(se$Parameter) == names(fit$coefficients$latent)[1], ][1, ]
  txt <- c(
    sprintf("%d réplications bootstrap en %.1f s (%.2f s par réplication) ; estimation : %.0f s pour n.boot = 100, %.1f min pour n.boot = 500.",
            n.boot, duree, par_rep, 100 * par_rep, 500 * par_rep / 60),
    sprintf("gamma = %.3f, SE = %.3f, IC bootstrap 95 %% [%.3f ; %.3f], p = %.4f : %s",
            g$Estimate, g$SE, g[["95%Lower"]], g[["95%Upper"]], g[["p-value"]],
            ifelse(g[["95%Lower"]] > 0 | g[["95%Upper"]] < 0,
                   "l'IC exclut 0, l'association entre marqueur et survie est significative.",
                   "l'IC contient 0, l'association n'est pas démontrée.")),
    "Pas de p-valeur pour les variances (U_*, Residual) : un test de Wald n'est pas adapté à un paramètre contraint à être positif.")
  if (n.boot < 100) {
    txt <- c(txt, sprintf("Avec n.boot = %d (< 100), les bornes des IC reposent sur très peu de valeurs extrêmes : elles sont instables. Utilisez au moins 100 à 200 réplications pour le rapport final.",
                          n.boot))
  }
  if (length(avertissements) > 0) {
    txt <- c(txt, paste("Avertissement(s) de joineR :", paste(unique(avertissements), collapse = " | ")))
  }

  list(objet = se,
       tableau = se,
       interpretation = paste(txt, collapse = "\n"),
       temps = duree)
}

# Exemple d'appel (environ 20 s pour n.boot = 30 sur heart.valve) :
# res <- e3_jointSE(fit.joint, n.boot = 30, seed = 2026)
# res$tableau; cat(res$interpretation)
