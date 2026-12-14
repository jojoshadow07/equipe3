# =============================================================================
# 00_objets_communs.R - Objets partagés entre les équipes 2, 3 et 4
# -----------------------------------------------------------------------------
# Chaque objet n'est créé QUE s'il n'existe pas déjà. Si l'équipe 2 a déjà
# créé heart.valve.jd ou heart.vgm, ses objets sont gardés tels quels.
# Notre travail tourne donc même avant la livraison de l'équipe 2.
#
# À sourcer APRÈS 00_setup.R.
#
# Objets lents (environ 20 s chacun) : heart.vgm (variogram) et fit.joint.se
# (bootstrap). Pour une application Shiny qui doit démarrer vite :
#   options(e3.objets_lents = FALSE)   # avant de sourcer ce fichier
# puis calculez-les à la demande avec e3_jointSE() et variogram().
# =============================================================================

# --- 1. heart.valve.jd : objet "jointdata" (équipe 2, à défaut créé ici) -----
if (!exists("heart.valve.jd")) {
  data(heart.valve, package = "joineR", envir = environment())
  heart.valve.jd <- jointdata(
    longitudinal = heart.valve[, c("num", "time", "log.lvmi")],
    survival     = UniqueVariables(heart.valve, c("fuyrs", "status"),
                                   id.col = "num"),
    baseline     = UniqueVariables(heart.valve, c("age", "hs", "sex"),
                                   id.col = "num"),
    id.col   = "num",
    time.col = "time"
  )
}

# Contrôle du contrat : les colonnes dont l'équipe 3 a besoin doivent exister,
# même si l'objet vient de l'équipe 2.
local({
  besoin <- list(longitudinal = c("num", "time", "log.lvmi"),
                 survival     = c("num", "fuyrs", "status"),
                 baseline     = c("num", "age", "hs", "sex"))
  for (bloc in names(besoin)) {
    manque <- setdiff(besoin[[bloc]], names(heart.valve.jd[[bloc]]))
    if (length(manque) > 0) {
      stop("heart.valve.jd$", bloc, " ne contient pas : ",
           paste(manque, collapse = ", "),
           ". Voir le contrat d'objets avec l'équipe 2.")
    }
  }
})

# --- 2. fit.joint : modèle conjoint de référence (personne 1) -----------------
# Sous-modèle longitudinal : log.lvmi ~ time + hs + age + sex,
#   effets aléatoires intercept + pente (model = "intslope").
# Sous-modèle de survie : Cox, Surv(fuyrs, status) ~ hs + age + sex.
# Association proportionnelle : gamma * (U0 + U1 * t).
if (!exists("fit.joint")) {
  fit.joint <- joint(
    data         = heart.valve.jd,
    long.formula = log.lvmi ~ time + hs + age + sex,
    surv.formula = Surv(fuyrs, status) ~ hs + age + sex,
    model        = "intslope"
  )
}

e3_objets_lents <- isTRUE(getOption("e3.objets_lents", TRUE))

# --- 3. heart.vgm : variogramme empirique (équipe 2, à défaut créé ici) -------
# Calculé sur les RÉSIDUS d'un modèle de moyenne (moindres carrés ordinaires
# log.lvmi ~ time + hs + age + sex), et non sur les mesures brutes : on retire
# la tendance moyenne pour ne garder que la structure de variance.
if (!exists("heart.vgm") && e3_objets_lents) {
  e3_d <- merge(heart.valve.jd$longitudinal, heart.valve.jd$baseline,
                by = "num")
  e3_r <- stats::resid(stats::lm(log.lvmi ~ time + hs + age + sex,
                                 data = e3_d))
  heart.vgm <- variogram(indv = e3_d$num, time = e3_d$time, Y = e3_r)
  rm(e3_d, e3_r)
}

# --- 4. fit.joint.se : erreurs standards bootstrap de fit.joint (personne 2) --
if (!exists("fit.joint.se") && e3_objets_lents) {
  set.seed(2026)
  fit.joint.se <- suppressWarnings(  # avertissement attendu : n.boot < 100
    jointSE(fitted = fit.joint,
            n.boot = getOption("e3.n.boot", 30))
  )
}

rm(e3_objets_lents)
