# R/e3_structure_joint.R - Personne 1 : structure d'un objet de classe "joint"
# Décrit chaque composant réellement présent dans l'objet (names(fit)), avec
# sa classe, sa taille et son rôle. Les noms ont été vérifiés sur joineR 1.2.9 :
# l'aide ?joint.object écrit "sigama.z", "log.lik" et "sep.loglike", alors que
# les vrais noms sont sigma.z, loglik et sep.loglik.
# Renvoie list(objet, tableau, interpretation, temps).

e3_structure_joint <- function(fit = fit.joint) {
  debut <- proc.time()[["elapsed"]]
  roles <- c(
    coefficients = "liste : fixed$longitudinal (beta_1), fixed$survival (beta_2), random (prédictions BLUP des effets aléatoires U_i, une ligne par sujet), latent (gamma)",
    sigma.z      = "VARIANCE résiduelle de l'erreur de mesure (et non un écart-type : summary(variance = FALSE) en prend la racine)",
    sigma.u      = "matrice de variance-covariance des effets aléatoires (U_0, U_1, ...)",
    hazard       = "risque de base (non paramétrique) estimé à chaque temps d'événement distinct",
    loglik       = "log-vraisemblance : jointlhood (totale) = jointy (part longitudinale) + jointn (part survie)",
    numIter      = "nombre d'itérations de l'algorithme EM",
    convergence  = "TRUE si l'EM a convergé avant max.it",
    model        = "structure d'association : int, intslope ou quad",
    sepassoc     = "TRUE si association séparée (un gamma par effet aléatoire)",
    sepests      = "estimations des modèles séparés si longsep / survsep = TRUE, sinon un message",
    compRisk     = "TRUE si deux causes d'événement (risques concurrents) ont été détectées",
    sep.loglik   = "log-vraisemblances des analyses séparées (sepy : modèle mixte seul)",
    formulae     = "formules longitudinale (lformula) et de survie (sformula)",
    data         = "objet jointdata utilisé (réutilisé par jointSE pour le bootstrap)",
    call         = "appel de la fonction")

  noms <- names(fit)
  tableau <- data.frame(
    composant = noms,
    classe = vapply(fit, function(x) class(x)[1], character(1)),
    taille = vapply(fit, function(x) if (is.matrix(x) || is.data.frame(x))
      paste(dim(x), collapse = " x ") else as.character(length(x)), character(1)),
    role = ifelse(noms %in% names(roles), roles[noms], "non documenté"),
    stringsAsFactors = FALSE)
  rownames(tableau) <- NULL

  txt <- c(
    sprintf("Objet de classe '%s' à %d composants.", class(fit)[1], length(noms)),
    sprintf("Effets aléatoires prédits pour %d sujets (coefficients$random) ; risque de base estimé en %d temps d'événement.",
            nrow(fit$coefficients$random), length(fit$hazard)),
    sprintf("Log-vraisemblance : totale %.2f = longitudinale %.2f + survie %.2f.",
            fit$loglik$jointlhood, fit$loglik$jointy, fit$loglik$jointn),
    "Écarts avec l'aide ?joint.object : 'sigama.z' -> sigma.z, 'log.lik' -> loglik, 'sep.loglike' -> sep.loglik ; sigma.z est une variance.")

  list(objet = noms,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_structure_joint(fit.joint); res$tableau
