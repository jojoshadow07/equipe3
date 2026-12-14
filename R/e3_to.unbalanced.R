# R/e3_to.unbalanced.R - Personne 2 : to.unbalanced
# Passe du format "équilibré" / large (une ligne par sujet, une colonne par
# temps de mesure) au format "déséquilibré" / long (une ligne par mesure),
# celui qu'attendent jointdata(), lme() et variogram().
# Données : mental, déjà au format large (Y.t0 ... Y.t8 aux semaines
# 0, 1, 2, 4, 6, 8). NB : la 3e colonne de la sortie garde le nom "Y.t0" ;
# on la renomme "Y" comme dans la vignette de joineR.
# Renvoie list(objet, tableau, interpretation, temps).

e3_to.unbalanced <- function(data = joineR::mental,
                             id.col = 1,
                             times = c(0, 1, 2, 4, 6, 8),
                             Y.col = 2:7,
                             other.col = 8:11,
                             nom_Y = "Y") {
  debut <- proc.time()[["elapsed"]]
  long <- to.unbalanced(data, id.col = id.col, times = times,
                        Y.col = Y.col, other.col = other.col)
  if (length(Y.col) == length(times)) names(long)[3] <- nom_Y

  n_na_large <- sum(is.na(data[, Y.col]))
  tableau <- data.frame(
    format = c("large (entrée)", "long (sortie)"),
    lignes = c(nrow(data), nrow(long)),
    colonnes = c(ncol(data), ncol(long)),
    mesures_NA = c(n_na_large, sum(is.na(long[[nom_Y]]))),
    stringsAsFactors = FALSE)

  txt <- c(
    sprintf("%d sujets x %d temps = %d lignes au format long (%d colonnes : %s).",
            nrow(data), length(times), nrow(long), ncol(long),
            paste(names(long), collapse = ", ")),
    sprintf("Les %d valeurs manquantes du format large deviennent %d lignes avec %s = NA : to.unbalanced garde une ligne par sujet et par temps prévu, même sans mesure.",
            n_na_large, sum(is.na(long[[nom_Y]])), nom_Y),
    "Avant jointdata() ou lme(), retirez ces lignes (long[!is.na(long$Y), ]) ou laissez la fonction les ignorer si elle le fait.")

  list(objet = long,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_to.unbalanced(mental); head(res$objet, 12); res$tableau
