# R/e3_tidy.joint.R - Personne 1 : tidy.joint
# tidy() (générique du paquet generics, ré-exporté par joineR) renvoie un
# data.frame : une ligne par paramètre. Avec se = sortie de jointSE(), il
# ajoute erreur standard, statistique de Wald, p-valeur et IC bootstrap.
#
# BUG constaté dans joineR 1.2.9 : tidy.joint() relie les SE aux paramètres
# par leur NOM seul (match(term, se$Parameter)). Quand une covariable est à la
# fois dans le sous-modèle longitudinal et dans le sous-modèle de survie
# (ici hs, age, sex), les lignes de survie reçoivent les SE et IC du
# sous-modèle longitudinal. Avec corriger = TRUE, on relie par
# (composante, nom), ce qui donne les bonnes valeurs.
# Renvoie list(objet, tableau, interpretation, temps).

e3_tidy.joint <- function(fit = fit.joint,
                          se = if (exists("fit.joint.se")) fit.joint.se else NULL,
                          conf.int = TRUE,
                          corriger = TRUE) {
  debut <- proc.time()[["elapsed"]]
  brut <- tidy(fit, se = se, conf.int = conf.int && !is.null(se))
  tab <- brut
  n_faux <- 0L

  if (!is.null(se) && corriger) {
    # La colonne Component de jointSE n'est remplie qu'en tête de bloc
    comp <- trimws(as.character(se$Component))
    comp[comp == ""] <- NA
    for (i in seq_along(comp)) if (is.na(comp[i]) && i > 1) comp[i] <- comp[i - 1]
    correspondance <- c(Longitudinal = "longitudinal", Failure = "survival",
                        Association = "association", Variance = "variance")
    cle_se  <- paste(correspondance[comp], trimws(se$Parameter))
    cle_tab <- paste(tab$component, tab$term)
    idx <- match(cle_tab, cle_se)
    tab$std.error <- se$SE[idx]
    pv <- se[["p-value"]][idx]
    tab$statistic <- ifelse(is.na(pv), NA_real_, tab$estimate / tab$std.error)
    tab$p.value <- pv
    if (conf.int) {
      tab$conf.low  <- se[["95%Lower"]][idx]
      tab$conf.high <- se[["95%Upper"]][idx]
    }
    n_faux <- sum(abs(brut$std.error - tab$std.error) > 1e-12, na.rm = TRUE)
  }

  # Rapport de risques instantanés (hazard ratio) pour la survie et gamma
  surv <- tab$component %in% c("survival", "association")
  tab$HR <- ifelse(surv, exp(tab$estimate), NA_real_)
  if (!is.null(se) && conf.int) {
    tab$HR.low  <- ifelse(surv, exp(tab$conf.low), NA_real_)
    tab$HR.high <- ifelse(surv, exp(tab$conf.high), NA_real_)
  }

  txt <- sprintf("%d paramètres : %s.", nrow(tab),
                 paste(names(table(tab$component)), table(tab$component),
                       sep = " = ", collapse = ", "))
  if (is.null(se)) {
    txt <- c(txt, "Sans sortie de jointSE(), les colonnes std.error, statistic et p.value valent NA.")
  } else {
    sig <- tab[!is.na(tab$p.value) & tab$p.value < 0.05, ]
    txt <- c(txt, sprintf("Paramètres significatifs au seuil 5 %% (Wald, SE bootstrap) : %s.",
                          if (nrow(sig) == 0) "aucun" else
                            paste(sprintf("%s/%s (p = %.4f)", sig$component, sig$term, sig$p.value),
                                  collapse = ", ")))
    if (corriger && n_faux > 0) {
      txt <- c(txt, sprintf("Correction appliquée : %d ligne(s) avaient une SE fausse dans tidy() de joineR (covariables présentes dans les deux sous-modèles).",
                            n_faux))
    }
  }

  list(objet = list(tidy_joineR = brut, tidy_corrige = tab),
       tableau = tab,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_tidy.joint(fit.joint, se = fit.joint.se, conf.int = TRUE)
# res$tableau                 # tableau corrigé, prêt pour renderTable()
# res$objet$tidy_joineR       # sortie brute de joineR (avec le bug)
