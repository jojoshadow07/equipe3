# R/e3_summary.joint.R - Personne 1 : summary.joint
# summary() d'un objet "joint" AFFICHE le résumé (cat) puis renvoie l'objet
# de façon invisible (classe "summary.joint"). Il n'existe pas de méthode
# print.summary.joint : print(summary(fit)) affiche donc toute la liste,
# données comprises. On capture ici l'affichage avec capture.output().
# Renvoie list(objet, tableau, interpretation, temps, sortie).

e3_summary.joint <- function(fit = fit.joint, variance = TRUE) {
  debut <- proc.time()[["elapsed"]]
  sortie <- utils::capture.output(res <- summary(fit, variance = variance))

  v <- c(diag(fit$sigma.u), Residual = fit$sigma.z)
  names(v) <- c(rownames(fit$sigma.u), "Residual")
  tableau <- data.frame(
    composante  = names(v),
    variance    = round(unname(v), 5),
    ecart_type  = round(sqrt(unname(v)), 4),
    stringsAsFactors = FALSE)

  # Part de la variance d'une mesure au temps 0 due aux différences entre sujets
  icc0 <- v[1] / (v[1] + v["Residual"])
  txt <- c(
    sprintf("%d observations longitudinales sur %d sujets ; EM %s en %d itérations.",
            res$nobs, res$ngrps,
            ifelse(res$convergence, "convergé", "NON convergé"), res$numIter),
    sprintf("Variance résiduelle (erreur de mesure) = %.4f, soit un écart-type de %.3f sur l'échelle du marqueur.",
            v["Residual"], sqrt(v["Residual"])),
    sprintf("Variance de l'intercept aléatoire U_0 = %.4f : au temps 0, %.0f %% de la variance d'une mesure vient des différences stables entre sujets (corrélation intra-sujet).",
            v[1], 100 * icc0))
  if (length(v) > 2) {
    txt <- c(txt, sprintf("Variance de la pente aléatoire U_1 = %.5f (écart-type %.4f par unité de temps) : les sujets n'évoluent pas tous au même rythme.",
                          v[2], sqrt(v[2])))
  }
  txt <- c(txt, "summary() ne donne aucune erreur standard : il faut jointSE() (bootstrap).")

  list(objet = res,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut,
       sortie = sortie)
}

# Exemple d'appel :
# res <- e3_summary.joint(fit.joint, variance = FALSE)
# cat(res$sortie, sep = "\n"); res$tableau
