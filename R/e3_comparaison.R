# R/e3_comparaison.R - Personne 3 : modèle conjoint contre modèles séparés
# Ajuste, avec les MÊMES covariables que fit.joint :
#   (a) un modèle linéaire mixte seul : nlme::lme, mêmes effets fixes, mêmes
#       effets aléatoires (intercept, + pente si intslope), méthode ML ;
#   (b) un modèle de Cox seul : survival::coxph, mêmes covariables de base ;
#   (c) le modèle conjoint (fit.joint), SE bootstrap si se est fourni.
# Bonus (bonus = TRUE) : Cox avec le marqueur en covariable dépendante du
# temps (dernière valeur observée, construite avec survival::tmerge).
# Utilise e3_tidy.joint() (SE bootstrap correctement appariées).
# Renvoie list(objet, tableau, interpretation, temps).

e3_comparaison <- function(data = heart.valve.jd, fit = fit.joint,
                           se = if (exists("fit.joint.se")) fit.joint.se else NULL,
                           bonus = TRUE) {
  debut <- proc.time()[["elapsed"]]
  id <- data$subj.col
  tcol <- data$time.col
  lf <- fit$formulae$lformula
  sf <- fit$formulae$sformula
  long <- merge(data$longitudinal, data$baseline, by = id)
  surv <- merge(data$survival, data$baseline, by = id)

  # (a) modèle mixte seul : même partie aléatoire que le modèle conjoint
  partie_alea <- switch(fit$model,
                        int = "1",
                        intslope = tcol,
                        quad = paste0(tcol, " + I(", tcol, "^2)"))
  rf <- stats::as.formula(paste("~", partie_alea, "|", id))
  m_lme <- lme(fixed = lf, random = rf, data = long, method = "ML",
               na.action = stats::na.omit)
  # (b) Cox seul
  m_cox <- coxph(sf, data = surv)

  # (c) modèle conjoint
  tj <- e3_tidy.joint(fit, se = se, conf.int = !is.null(se))$tableau

  ligne <- function(comp, param, e_sep, se_sep, e_j, se_j, lo_j, hi_j) {
    data.frame(composante = comp, parametre = param,
               separe_est = e_sep, separe_se = se_sep,
               separe_ic = sprintf("[%.4f ; %.4f]", e_sep - 1.96 * se_sep, e_sep + 1.96 * se_sep),
               joint_est = e_j, joint_se_boot = se_j,
               joint_ic_boot = ifelse(is.na(lo_j), NA, sprintf("[%.4f ; %.4f]", lo_j, hi_j)),
               ecart_pct = 100 * (e_j - e_sep) / abs(e_sep),
               stringsAsFactors = FALSE)
  }
  get_j <- function(comp, term, col) {
    v <- tj[tj$component == comp & tj$term == term, col]
    if (length(v) == 0 || is.null(v)) NA_real_ else v
  }
  b_lme <- nlme::fixef(m_lme)
  se_lme <- sqrt(diag(stats::vcov(m_lme)))
  b_cox <- stats::coef(m_cox)
  se_cox <- sqrt(diag(stats::vcov(m_cox)))
  col_lo <- if ("conf.low" %in% names(tj)) "conf.low" else "estimate"
  col_hi <- if ("conf.high" %in% names(tj)) "conf.high" else "estimate"
  sans_ic <- !("conf.low" %in% names(tj))

  tab_long <- do.call(rbind, lapply(names(b_lme), function(p) ligne(
    "longitudinal (lme seul vs conjoint)", p, b_lme[[p]], se_lme[[p]],
    get_j("longitudinal", p, "estimate"), get_j("longitudinal", p, "std.error"),
    if (sans_ic) NA else get_j("longitudinal", p, col_lo),
    if (sans_ic) NA else get_j("longitudinal", p, col_hi))))
  tab_surv <- do.call(rbind, lapply(names(b_cox), function(p) ligne(
    "survie (Cox seul vs conjoint)", p, b_cox[[p]], se_cox[[p]],
    get_j("survival", p, "estimate"), get_j("survival", p, "std.error"),
    if (sans_ic) NA else get_j("survival", p, col_lo),
    if (sans_ic) NA else get_j("survival", p, col_hi))))
  g_nom <- names(fit$coefficients$latent)[1]
  tab_assoc <- ligne("association (pas d'équivalent séparé)", g_nom, NA_real_, NA_real_,
                     get_j("association", g_nom, "estimate"),
                     get_j("association", g_nom, "std.error"),
                     if (sans_ic) NA else get_j("association", g_nom, col_lo),
                     if (sans_ic) NA else get_j("association", g_nom, col_hi))
  tab_assoc$separe_ic <- NA
  tableau <- rbind(tab_long, tab_surv, tab_assoc)

  # Bonus : Cox avec marqueur dépendant du temps (dernière valeur observée)
  m_td <- NULL; info_td <- NULL
  if (bonus) {
    v_surv <- all.vars(sf)[1:2]               # temps, statut
    y_nom <- all.vars(lf)[1]                  # marqueur
    # tmerge() lit ses arguments sans les évaluer (évaluation non standard) :
    # eval(substitute()) y insère les NOMS de colonnes tirés de nos propres
    # formules. Aucune chaîne venant de l'utilisateur n'est exécutée.
    b <- surv; b$idx_ <- b[[id]]
    l <- long[!is.na(long[[y_nom]]), ]; l$idx_ <- l[[id]]
    td <- eval(substitute(
      survival::tmerge(b, b, id = idx_, evt_ = event(TT, SS)),
      list(TT = as.name(v_surv[1]), SS = as.name(v_surv[2]))))
    td <- eval(substitute(
      survival::tmerge(td, l, id = idx_, marqueur_ = tdc(TL, YY)),
      list(TL = as.name(tcol), YY = as.name(y_nom))))
    f_td <- stats::update(sf, survival::Surv(tstart, tstop, evt_) ~ . + marqueur_)
    m_td <- coxph(f_td, data = td)
    perdus <- sum(is.na(td$marqueur_))
    evts_perdus <- sum(td$evt_[is.na(td$marqueur_)])
    info_td <- c(intervalles = nrow(td), sans_mesure = perdus, evenements_perdus = evts_perdus)
    b_td <- stats::coef(m_td)[["marqueur_"]]
    se_td <- sqrt(stats::vcov(m_td)["marqueur_", "marqueur_"])
    tableau <- rbind(tableau, ligne("bonus : Cox, marqueur dépendant du temps (LOCF) vs gamma",
                                    paste(y_nom, "(dernière valeur)"), b_td, se_td,
                                    get_j("association", g_nom, "estimate"),
                                    get_j("association", g_nom, "std.error"),
                                    if (sans_ic) NA else get_j("association", g_nom, col_lo),
                                    if (sans_ic) NA else get_j("association", g_nom, col_hi)))
  }
  rownames(tableau) <- NULL
  num <- sapply(tableau, is.numeric)
  tableau[num] <- lapply(tableau[num], function(x) round(x, 4))

  # Log-vraisemblances : ce qui est comparable et ce qui ne l'est pas
  logv <- data.frame(
    modele = c("conjoint : totale", "conjoint : part longitudinale (jointy)",
               "conjoint : part survie (jointn)", "lme seul (ML)",
               "Cox seul (vraisemblance PARTIELLE)"),
    logLik = round(c(fit$loglik$jointlhood, fit$loglik$jointy, fit$loglik$jointn,
                     as.numeric(stats::logLik(m_lme)), m_cox$loglik[2]), 2),
    stringsAsFactors = FALSE)

  # Interprétation
  pt <- tableau[tableau$composante == "longitudinal (lme seul vs conjoint)" &
                  tableau$parametre == tcol, ]
  txt <- c(sprintf("Pente moyenne de %s : %.4f par unité de temps avec lme seul contre %.4f avec le modèle conjoint (écart %.0f %%).",
                   all.vars(lf)[1], pt$separe_est, pt$joint_est, pt$ecart_pct))
  if (!is.na(pt$joint_est) && abs(pt$joint_est) < abs(pt$separe_est)) {
    txt <- c(txt, "Sens attendu : l'analyse séparée accentue la pente, car les sujets aux valeurs élevées meurent et sortent de l'étude, et les survivants mesurés tard ont des valeurs plus basses. Le modèle conjoint relie la sortie au niveau latent du marqueur et corrige ce biais de sortie informative.")
  }
  if (!is.na(pt$joint_se_boot) && abs(pt$joint_est - pt$separe_est) < pt$joint_se_boot) {
    txt <- c(txt, sprintf("Mais l'écart (%.4f) est inférieur à une erreur standard (%.4f) : ici, la correction ne change pas les conclusions sur le marqueur.",
                          abs(pt$joint_est - pt$separe_est), pt$joint_se_boot))
  }
  ts <- tableau[tableau$composante == "survie (Cox seul vs conjoint)", ]
  txt <- c(txt, sprintf("Survie : %s.", paste(sprintf("%s HR %.3f (Cox seul) contre %.3f (conjoint)",
                                                       ts$parametre, exp(ts$separe_est), exp(ts$joint_est)),
                                               collapse = " ; ")))
  ta <- tableau[tableau$composante == "association (pas d'équivalent séparé)", ]
  txt <- c(txt, sprintf("gamma = %.3f%s : information que les modèles séparés ignorent (ils supposent gamma = 0).",
                        ta$joint_est,
                        ifelse(is.na(ta$joint_se_boot), " (SE non calculée : fournir se = sortie de jointSE)",
                               sprintf(", SE bootstrap %.3f, IC %s", ta$joint_se_boot, ta$joint_ic_boot))))
  if (bonus) {
    tb <- tableau[nrow(tableau), ]
    txt <- c(txt, sprintf("Bonus : le Cox avec la dernière valeur observée donne %.3f (HR %.2f pour +1 unité) contre gamma = %.3f. Ce ne sont pas exactement les mêmes paramètres (gamma porte sur l'écart latent du sujet à la moyenne de son groupe, le Cox sur la valeur mesurée), mais tous deux mesurent le lien marqueur-risque. Le coefficient du Cox est tiré vers 0 (dilution par l'erreur de mesure) et la valeur reste figée entre deux visites ; le modèle conjoint utilise une trajectoire latente sans erreur et continue dans le temps. %d intervalle(s) avant la première mesure exclus (%d événement(s)).",
                          tb$separe_est, exp(tb$separe_est), tb$joint_est,
                          info_td[["sans_mesure"]], info_td[["evenements_perdus"]]))
  }
  txt <- c(txt, "Log-vraisemblances : la part longitudinale du modèle conjoint (jointy) se compare à celle du lme seul (ML, mêmes données) ; la vraisemblance partielle de coxph n'est PAS sur la même échelle que la part survie du modèle conjoint (qui inclut le risque de base) : on ne les additionne pas pour un test.")

  list(objet = list(lme = m_lme, cox = m_cox, cox_td = m_td,
                    logvraisemblances = logv, info_td = info_td),
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_comparaison(heart.valve.jd, fit.joint, se = fit.joint.se, bonus = TRUE)
# res$tableau; res$objet$logvraisemblances; cat(res$interpretation)
