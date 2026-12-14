# R/e3_glance.joint.R - Personne 1 : glance.joint
# glance() renvoie UNE ligne de statistiques globales par modèle :
# logLik, AIC, BIC, nobs, nsubj, convergence, iter.
# Calcul vérifié dans le code de joineR 1.2.9 :
#   k   = nb effets fixes longitudinaux + nb effets fixes de survie
#         + nb paramètres d'association + nb variances de U + 1 (résiduelle)
#   AIC = -2 logLik + 2 k ;  BIC = -2 logLik + k log(nombre de SUJETS)
# Les covariances entre effets aléatoires et le risque de base ne sont pas
# comptés dans k.
# Renvoie list(objet, tableau, interpretation, temps).

e3_glance.joint <- function(fits = list(reference = fit.joint)) {
  debut <- proc.time()[["elapsed"]]
  if (inherits(fits, "joint")) fits <- list(modele = fits)
  if (is.null(names(fits))) names(fits) <- paste0("modele_", seq_along(fits))

  lignes <- lapply(fits, glance)
  tableau <- do.call(rbind, lignes)
  tableau$k <- round((tableau$AIC + 2 * tableau$logLik) / 2)
  tableau <- cbind(modele = names(fits), tableau, stringsAsFactors = FALSE)
  rownames(tableau) <- NULL

  txt <- sprintf("%s : logLik = %.2f, AIC = %.2f, BIC = %.2f, %d paramètres comptés, %d observations, %d sujets, %s en %d itérations.",
                 tableau$modele, tableau$logLik, tableau$AIC, tableau$BIC, tableau$k,
                 tableau$nobs, tableau$nsubj,
                 ifelse(tableau$convergence, "convergé", "NON convergé"), tableau$iter)
  if (nrow(tableau) > 1) {
    txt <- c(txt, sprintf("Plus petit AIC : %s ; plus petit BIC : %s. Comparer AIC/BIC n'a de sens que pour des modèles ajustés sur les MÊMES données.",
                          tableau$modele[which.min(tableau$AIC)],
                          tableau$modele[which.min(tableau$BIC)]))
  }

  list(objet = lignes,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_glance.joint(list(int = fit_int, intslope = fit.joint))
# res$tableau
