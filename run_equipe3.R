# =============================================================================
# run_equipe3.R - Exécute TOUTES les analyses de l'équipe 3, sans modification
# -----------------------------------------------------------------------------
# Lancer depuis la racine du projet ou depuis le dossier equipe3/ :
#   source("equipe3/run_equipe3.R", encoding = "UTF-8")   ou   Rscript run_equipe3.R
# Durée totale : environ 2 minutes (jointSE et variogram sont les plus longs).
# Les figures sont enregistrées dans equipe3/sorties/figures/ (PNG, pour le
# rapport LaTeX). Mettre E3_FIGURES <- FALSE pour ne pas les écrire.
# =============================================================================

e3_dir <- if (file.exists("00_setup.R")) "." else "equipe3"
source(file.path(e3_dir, "00_setup.R"), chdir = TRUE, encoding = "UTF-8")

cat("\n==================== ÉTAPE 0 : versions ====================\n")
cat("joineR", as.character(packageVersion("joineR")),
    "| survival", as.character(packageVersion("survival")),
    "| nlme", as.character(packageVersion("nlme")), "\n")
print(utils::sessionInfo())

cat("\nCréation des objets communs (fit.joint, heart.vgm, fit.joint.se)...\n")
t_obj <- system.time(
  source(file.path(e3_dir, "00_objets_communs.R"), chdir = TRUE, encoding = "UTF-8")
)[["elapsed"]]
cat(sprintf("Objets communs prêts en %.1f s.\n", t_obj))

E3_FIGURES <- if (exists("E3_FIGURES")) E3_FIGURES else TRUE
dossier_fig <- file.path(e3_dir, "sorties", "figures")
if (E3_FIGURES) dir.create(dossier_fig, recursive = TRUE, showWarnings = FALSE)

afficher <- function(titre, res) {
  cat("\n\n==================== ", titre, " ====================\n", sep = "")
  old <- options(width = 160)
  print(res$tableau, row.names = FALSE)
  options(old)
  cat("\n--- Interprétation ---\n", res$interpretation, "\n", sep = "")
  cat(sprintf("--- Temps : %.2f s ---\n", res$temps))
  invisible(res)
}
figure <- function(nom, dessin, largeur = 900, hauteur = 650) {
  if (E3_FIGURES) {
    grDevices::png(file.path(dossier_fig, paste0(nom, ".png")),
                   width = largeur, height = hauteur, res = 110)
    dessin()
    grDevices::dev.off()
    cat("Figure enregistrée :", file.path(dossier_fig, paste0(nom, ".png")), "\n")
  }
  if (interactive()) dessin()
}

# ------------------------------ PERSONNE 1 ----------------------------------
r_joint <- afficher("P1 - joint() : comparaison des structures d'association",
                    e3_joint(heart.valve.jd, model = "intslope", comparer = TRUE))
r_sum <- e3_summary.joint(fit.joint)
cat("\n\n==================== P1 - summary.joint ====================\n")
cat(r_sum$sortie, sep = "\n")
afficher("P1 - summary.joint : composantes de variance", r_sum)
afficher("P1 - structure de l'objet 'joint'", e3_structure_joint(fit.joint))
cat("\nAperçu des effets aléatoires prédits (BLUP), 5 premiers sujets :\n")
print(utils::head(fit.joint$coefficients$random, 5))
r_tidy <- e3_tidy.joint(fit.joint, se = fit.joint.se, conf.int = TRUE)
cat("\n\n==================== P1 - tidy.joint : sortie BRUTE de joineR ====================\n")
print(r_tidy$objet$tidy_joineR, row.names = FALSE)
afficher("P1 - tidy.joint : sortie CORRIGÉE + HR", r_tidy)
fits_modeles <- lapply(c(int = "int", intslope = "intslope", quad = "quad"), function(m)
  joint(heart.valve.jd, log.lvmi ~ time + hs + age + sex,
        Surv(fuyrs, status) ~ hs + age + sex, model = m))
afficher("P1 - glance.joint", e3_glance.joint(fits_modeles))
r_sim <- e3_simjoint(n = 500, n.rep = 1, seed = 2026)
cat("\n\n==================== P1 - simjoint : structure de la sortie ====================\n")
utils::str(r_sim$objet$simulation)
afficher("P1 - simjoint : 1 jeu simulé, vrai / estimé", r_sim)
afficher("P1 - simjoint : 20 jeux simulés (biais moyen)",
         e3_simjoint(n = 500, n.rep = 20, seed = 2026))

# ------------------------------ PERSONNE 2 ----------------------------------
afficher("P2 - jointSE (n.boot = 30)", e3_jointSE(fit.joint, n.boot = 30, seed = 2026))
r_unb <- afficher("P2 - to.unbalanced (mental)", e3_to.unbalanced(mental))
cat("\nPremières lignes du format long :\n"); print(utils::head(r_unb$objet, 8))
afficher("P2 - to.balanced (aller-retour mental + contre-exemple heart.valve)",
         e3_to.balanced(mental))
r_bal <- afficher("P2 - summarybal (mental)", e3_summarybal(mental))
cat("\nMatrice de corrélation entre temps :\n")
print(round(r_bal$objet$summarybal$cor.mtx, 2))
afficher("P2 - subset.jointdata (décédés / censurés)", e3_subset.jointdata(heart.valve.jd))
afficher("P2 - sample.jointdata (20 sujets)", e3_sample.jointdata(heart.valve.jd, size = 20))
afficher("P2 - sample.jointdata (100 sujets, temps de joint)",
         e3_sample.jointdata(heart.valve.jd, size = 100, seed = 1))
afficher("P2 - summary.jointdata (heart.valve.jd, non équilibré)",
         e3_summary.jointdata(heart.valve.jd))
mental.jd <- local({
  ml <- e3_to.unbalanced(mental)$objet
  jointdata(longitudinal = ml[, c("id", "time", "Y")],
            survival = UniqueVariables(ml, c("surv.time", "cens.ind"), id.col = "id"),
            baseline = UniqueVariables(ml, "treat", id.col = "id"),
            id.col = "id", time.col = "time")
})
afficher("P2 - summary.jointdata (mental.jd, équilibré)", e3_summary.jointdata(mental.jd))

# ------------------------------ PERSONNE 3 ----------------------------------
figure("p3_plot_jointdata", function() e3_plot.jointdata(heart.valve.jd))
figure("p3_lines_statut", function() e3_lines.jointdata(heart.valve.jd, mode = "statut"))
figure("p3_lines_echantillon", function() e3_lines.jointdata(heart.valve.jd, mode = "echantillon", size = 5, seed = 1))
figure("p3_points_jointdata", function() e3_points.jointdata(heart.valve.jd, size = 4, seed = 7))
figure("p3_plot_vargm", function() e3_plot.vargm(heart.vgm, points = FALSE))
figure("p3_plot_vargm_points", function() e3_plot.vargm(heart.vgm, points = TRUE))
afficher("P3 - lecture du variogramme", e3_resume_vargm(heart.vgm))
r_cmp <- afficher("P3 - comparaison conjoint / lme seul / Cox seul (+ bonus)",
                  e3_comparaison(heart.valve.jd, fit.joint, se = fit.joint.se, bonus = TRUE))
cat("\nLog-vraisemblances :\n"); print(r_cmp$objet$logvraisemblances, row.names = FALSE)
cat("\nCox avec marqueur dépendant du temps (bonus) :\n"); print(summary(r_cmp$objet$cox_td)$coefficients)

cat("\n\nFIN : toutes les analyses de l'équipe 3 ont été exécutées.\n")
