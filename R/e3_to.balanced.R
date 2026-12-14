# R/e3_to.balanced.R - Personne 2 : to.balanced
# Passe du format long (une ligne par mesure) au format large (une ligne par
# sujet, une colonne par temps observé). Exemple principal : aller-retour
# mental (large) -> to.unbalanced -> to.balanced, puis vérification qu'on
# retrouve exactement les mêmes valeurs. Contre-exemple : heart.valve, dont
# les temps de mesure sont irréguliers (temps continus en années).
# Renvoie list(objet, tableau, interpretation, temps).

e3_to.balanced <- function(data_large = joineR::mental,
                           times = c(0, 1, 2, 4, 6, 8),
                           Y.col = 2:7,
                           other.col = 8:11,
                           contre_exemple = TRUE) {
  debut <- proc.time()[["elapsed"]]
  long <- to.unbalanced(data_large, id.col = 1, times = times,
                        Y.col = Y.col, other.col = other.col)
  names(long)[3] <- "Y"
  large <- to.balanced(long, id.col = 1, time.col = 2, Y.col = 3,
                       other.col = 4:ncol(long))

  # Vérification de l'aller-retour, sujet par sujet et temps par temps
  orig <- as.matrix(data_large[order(data_large[[1]]), Y.col])
  retour <- as.matrix(large[order(large[[1]]), 2:(1 + length(times))])
  identiques <- isTRUE(all.equal(unname(orig), unname(retour),
                                 check.attributes = FALSE))

  tableau <- data.frame(
    jeu = c("mental large (origine)", "mental long", "mental large (retour)"),
    lignes = c(nrow(data_large), nrow(long), nrow(large)),
    colonnes = c(ncol(data_large), ncol(long), ncol(large)),
    NA_mesures = c(sum(is.na(orig)), sum(is.na(long$Y)), sum(is.na(retour))),
    stringsAsFactors = FALSE)

  if (contre_exemple) {
    hv <- joineR::heart.valve
    hv_large <- to.balanced(hv[, c("num", "time", "log.lvmi")], id.col = 1,
                            time.col = 2, Y.col = 3)
    tableau <- rbind(tableau, data.frame(
      jeu = "heart.valve large (temps irréguliers)",
      lignes = nrow(hv_large), colonnes = ncol(hv_large),
      NA_mesures = sum(is.na(hv_large[, -1])), stringsAsFactors = FALSE))
  }

  txt <- c(
    sprintf("Aller-retour mental : %s (%d mesures manquantes avant comme après).",
            ifelse(identiques, "valeurs identiques, aucune perte d'information",
                   "DIFFÉRENCES détectées, vérifier les arguments"),
            sum(is.na(orig))),
    sprintf("Noms des colonnes au retour : %s.", paste(names(large), collapse = ", ")))
  if (contre_exemple) {
    txt <- c(txt, sprintf("heart.valve : %d sujets mais %d colonnes au format large, dont %.1f %% de NA : avec des temps irréguliers, chaque temps distinct devient une colonne. Le format large n'a de sens que pour un plan équilibré (mêmes temps pour tous).",
                          nrow(hv_large), ncol(hv_large),
                          100 * mean(is.na(hv_large[, -1]))))
  }

  list(objet = large,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_to.balanced(mental); res$tableau; cat(res$interpretation)
