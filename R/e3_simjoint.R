# R/e3_simjoint.R - Personne 1 : simjoint
# Simule des données à partir d'un modèle conjoint aux paramètres CONNUS,
# les convertit en "jointdata", réajuste joint() et compare estimé / vrai.
# C'est une validation de l'estimateur.
#
# Modèle simulé (lu dans le code de joineR 1.2.9, fonction interne simdat) :
#   Y_ij = b1[1] + b1[2] ctsx_i + b1[3] binx_i + b1[4] t_j + U0_i + U1_i t_j + e_ij
#   e_ij ~ N(0, vare)            (vare est une VARIANCE, malgré l'aide)
#   (U0, U1) ~ N(0, sigu)
#   h_i(t) = exp(theta0 + theta1 t) exp(b2[1] ctsx_i + b2[2] binx_i + gamma (U0_i + U1_i t))
#   mesures aux temps 0, 1, ..., ntms - 1, arrêtées à l'événement ou à la censure.
# Avec sepassoc = FALSE, gamma doit être de longueur 1 (la valeur par défaut
# c(1, 0.1) déclenche un avertissement).
# n.rep > 1 : répète la simulation pour estimer le biais moyen.
# Renvoie list(objet, tableau, interpretation, temps).

e3_simjoint <- function(n = 500, ntms = 6,
                        b1 = c(1, 0.5, -0.5, 0.2),
                        b2 = c(0.5, -0.5),
                        gamma = 0.5,
                        sigu = diag(c(0.5, 0.05)),
                        vare = 0.1,
                        theta0 = -4, theta1 = 0.3,
                        n.rep = 1,
                        seed = 2026) {
  debut <- proc.time()[["elapsed"]]
  set.seed(seed)

  une_rep <- function() {
    sim <- suppressMessages(simjoint(
      n = n, model = "intslope", sepassoc = FALSE, ntms = ntms,
      b1 = b1, b2 = b2, gamma = gamma, sigu = sigu, vare = vare,
      theta0 = theta0, theta1 = theta1))
    # Conversion vers jointdata : id, temps, mesure dans cet ordre ;
    # covariables de base (une ligne par sujet) dans baseline.
    jd <- jointdata(
      longitudinal = sim$longitudinal[, c("id", "time", "Y")],
      survival     = sim$survival[, c("id", "survtime", "cens")],
      baseline     = sim$survival[, c("id", "ctsx", "binx")],
      id.col = "id", time.col = "time")
    fit <- joint(jd, long.formula = Y ~ ctsx + binx + time,
                 surv.formula = Surv(survtime, cens) ~ ctsx + binx,
                 model = "intslope")
    est <- c(fit$coefficients$fixed$longitudinal[, 1],
             fit$coefficients$fixed$survival,
             fit$coefficients$latent,
             diag(fit$sigma.u), fit$sigma.z)
    list(sim = sim, jd = jd, fit = fit, est = est,
         pct_evt = 100 * mean(sim$survival$cens))
  }

  reps <- lapply(seq_len(n.rep), function(i) une_rep())
  est <- do.call(rbind, lapply(reps, `[[`, "est"))

  parametre <- c("long: (Intercept)", "long: ctsx", "long: binx", "long: time",
                 "surv: ctsx", "surv: binx", "gamma_0",
                 "Var(U_0)", "Var(U_1)", "Var(résiduelle)")
  vrai <- c(b1, b2, gamma[1], diag(sigu), vare)
  moy <- colMeans(est)
  tableau <- data.frame(parametre = parametre,
                        vrai = vrai,
                        estime = round(moy, 4),
                        ecart = round(moy - vrai, 4),
                        ecart_relatif_pct = round(100 * (moy - vrai) / vrai, 1),
                        stringsAsFactors = FALSE)
  if (n.rep > 1) tableau$ecart_type_MC <- round(apply(est, 2, stats::sd), 4)

  pire <- tableau$parametre[which.max(abs(tableau$ecart_relatif_pct))]
  txt <- c(
    sprintf("%d jeu(x) simulé(s) de %d sujets ; %.0f %% d'événements en moyenne ; %d mesures longitudinales dans le premier jeu.",
            n.rep, n, mean(sapply(reps, `[[`, "pct_evt")), nrow(reps[[1]]$sim$longitudinal)),
    sprintf("Écart relatif médian |estimé - vrai| / vrai : %.1f %% ; le plus grand concerne %s (%.1f %%).",
            stats::median(abs(tableau$ecart_relatif_pct)), pire,
            tableau$ecart_relatif_pct[tableau$parametre == pire]),
    if (n.rep == 1) "Avec une seule simulation, l'écart mélange biais et variabilité d'échantillonnage : augmentez n.rep pour mesurer un vrai biais."
    else "L'écart moyen sur les répétitions estime le biais ; l'écart-type Monte-Carlo mesure la variabilité de l'estimateur.")

  list(objet = list(simulation = reps[[1]]$sim, jointdata = reps[[1]]$jd,
                    fit = reps[[1]]$fit, estimations = est),
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_simjoint(n = 500, n.rep = 1, seed = 2026)
# res$tableau; str(res$objet$simulation)
