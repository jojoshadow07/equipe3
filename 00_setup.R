# =============================================================================
# 00_setup.R - Équipe 3 (joineR) : chargement des paquets et des fonctions e3_*
# -----------------------------------------------------------------------------
# Aucun install.packages() ici. Installation unique, à faire une fois :
#   install.packages(c("joineR", "survival", "nlme"))
# Version testée : R 4.6.2, joineR 1.2.9, survival et nlme livrés avec R.
#
# Utilisation depuis la racine du projet (ex. app Shiny de l'équipe 4) :
#   source("equipe3/00_setup.R", chdir = TRUE, encoding = "UTF-8")
#   source("equipe3/00_objets_communs.R", chdir = TRUE, encoding = "UTF-8")
# chdir = TRUE : les chemins relatifs ci-dessous partent du dossier equipe3/.
# =============================================================================

e3_paquets <- c("joineR", "survival", "nlme")
e3_manquants <- e3_paquets[!vapply(e3_paquets, requireNamespace,
                                   logical(1), quietly = TRUE)]
if (length(e3_manquants) > 0) {
  stop("Paquets manquants : ", paste(e3_manquants, collapse = ", "),
       ". Installez-les une fois avec install.packages().")
}

suppressPackageStartupMessages({
  library(joineR)    # modèles conjoints (joint, jointSE, jointdata, ...)
  library(survival)  # Surv(), coxph(), tmerge()
  library(nlme)      # lme() : modèle linéaire mixte seul
})

if (utils::packageVersion("joineR") < "1.2.9") {
  warning("joineR < 1.2.9 : tidy(), glance() et la colonne p-value de ",
          "jointSE() n'existent pas. Mettez joineR à jour.")
}

# Chargement de toutes les fonctions de l'équipe 3 (un fichier = une fonction)
for (e3_f in list.files("R", pattern = "^e3_.*\\.R$", full.names = TRUE)) {
  source(e3_f, encoding = "UTF-8")
}
rm(e3_f, e3_paquets, e3_manquants)
