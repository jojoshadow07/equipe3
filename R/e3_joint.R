# R/e3_joint.R - Personne 1 : joint()
# Ajuste le modèle conjoint demandé et, si comparer = TRUE, compare les
# structures d'association : "int", "intslope", "quad" et "intslope" avec
# association séparée (sepassoc = TRUE).
# Renvoie list(objet, tableau, interpretation, temps).

e3_joint <- function(data = heart.valve.jd,
                     long.formula = log.lvmi ~ time + hs + age + sex,
                     surv.formula = Surv(fuyrs, status) ~ hs + age + sex,
                     model = "intslope",
                     sepassoc = FALSE,
                     comparer = TRUE) {
  debut <- proc.time()[["elapsed"]]
  nom_data <- deparse(substitute(data))

  ajuster <- function(m, sep) {
    t0 <- proc.time()[["elapsed"]]
    f <- joint(data = data, long.formula = long.formula,
               surv.formula = surv.formula, model = m, sepassoc = sep)
    # Appel lisible dans summary() : nom de l'objet et formules en clair
    f$call$data <- as.name(nom_data)
    f$call$long.formula <- long.formula
    f$call$surv.formula <- surv.formula
    attr(f, "temps") <- proc.time()[["elapsed"]] - t0
    f
  }

  fit <- ajuster(model, sepassoc)

  configs <- data.frame(model = model, sepassoc = sepassoc)
  if (comparer) {
    configs <- unique(rbind(configs, data.frame(
      model    = c("int", "intslope", "quad", "intslope"),
      sepassoc = c(FALSE, FALSE, FALSE, TRUE))))
  }
  fits <- lapply(seq_len(nrow(configs)), function(i) {
    if (configs$model[i] == model && configs$sepassoc[i] == sepassoc) fit
    else ajuster(configs$model[i], configs$sepassoc[i])
  })
  names(fits) <- paste0(configs$model, ifelse(configs$sepassoc, "_sep", ""))

  tableau <- do.call(rbind, lapply(names(fits), function(nm) {
    f <- fits[[nm]]
    g <- glance(f)
    data.frame(
      structure   = f$model,
      sepassoc    = f$sepassoc,
      gamma       = paste(sprintf("%s = %.3f", names(f$coefficients$latent),
                                  f$coefficients$latent), collapse = " ; "),
      logLik      = round(g$logLik, 2),
      AIC         = round(g$AIC, 2),
      BIC         = round(g$BIC, 2),
      iterations  = g$iter,
      convergence = g$convergence,
      temps_s     = round(attr(f, "temps"), 2),
      row.names   = nm, stringsAsFactors = FALSE)
  }))

  # Interprétation de gamma (association proportionnelle) en clair
  g0 <- fit$coefficients$latent[1]
  sd_u0 <- sqrt(fit$sigma.u[1, 1])
  txt <- c(
    sprintf("Modèle %s (association %s), convergence %s en %d itérations EM, log-vraisemblance %.2f.",
            fit$model, ifelse(fit$sepassoc, "séparée", "proportionnelle"),
            ifelse(fit$convergence, "atteinte", "NON atteinte"),
            fit$numIter, fit$loglik$jointlhood),
    sprintf("gamma_0 = %.3f : %s.", g0,
            ifelse(g0 > 0,
                   "un sujet dont la trajectoire latente du marqueur est au-dessus de la moyenne prévue par ses covariables a un risque d'événement plus élevé",
                   "un sujet dont la trajectoire latente du marqueur est au-dessus de la moyenne prévue par ses covariables a un risque d'événement plus faible")),
    sprintf("Un écart latent de +0,1 sur l'échelle du marqueur multiplie le risque instantané par exp(0,1 x %.3f) = %.2f ; un écart d'un écart-type de l'intercept aléatoire (%.3f) le multiplie par %.2f.",
            g0, exp(0.1 * g0), sd_u0, exp(g0 * sd_u0)))
  if (comparer) {
    meilleur <- rownames(tableau)[which.min(tableau$AIC)]
    txt <- c(txt, sprintf("Plus petit AIC parmi les structures comparées : %s (AIC = %.2f).",
                          meilleur, min(tableau$AIC)))
    if (all(c("intslope", "intslope_sep") %in% rownames(tableau))) {
      lr <- 2 * (tableau["intslope_sep", "logLik"] - tableau["intslope", "logLik"])
      txt <- c(txt, sprintf("Test du rapport de vraisemblance, association séparée contre proportionnelle (modèles emboîtés, 1 ddl) : LR = %.2f, p = %.3f.",
                            lr, stats::pchisq(lr, df = 1, lower.tail = FALSE)))
    }
  }
  if (!fit$convergence) txt <- c(txt, "ATTENTION : l'algorithme EM n'a pas convergé, augmentez max.it.")

  list(objet = fit,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel (après source("00_setup.R") et source("00_objets_communs.R")) :
# res <- e3_joint(heart.valve.jd, model = "intslope", comparer = TRUE)
# res$tableau; cat(res$interpretation)
