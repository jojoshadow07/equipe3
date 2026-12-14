# R/e3_resume_vargm.R - Personne 3 : chiffres pour interpréter plot.vargm
# Fonction d'analyse qui accompagne le graphique e3_plot.vargm() :
# moyenne des demi-carrés v par classe d'écart de temps u, puis lecture
#   - effet pépite (nugget) : niveau du variogramme quand u -> 0
#     = variance de l'erreur de mesure ;
#   - palier (sill) : sigma2 = variance totale ;
#   - sigma2 - pépite : variance due aux différences entre sujets (effets
#     aléatoires) ; si le variogramme MONTE avec u, la corrélation baisse
#     avec l'écart de temps : pente aléatoire ou corrélation sérielle.
# Renvoie list(objet, tableau, interpretation, temps).

e3_resume_vargm <- function(vgm = heart.vgm,
                            bornes = c(0, 0.5, 1, 2, 3, 4, 6, 8, Inf)) {
  debut <- proc.time()[["elapsed"]]
  u <- vgm$svar[, 1]
  v <- vgm$svar[, 2]
  classe <- cut(u, breaks = bornes, include.lowest = TRUE, right = TRUE)
  tableau <- data.frame(classe_u = levels(classe),
                        paires = as.vector(table(classe)),
                        v_moyen = round(as.vector(tapply(v, classe, mean)), 4),
                        stringsAsFactors = FALSE)
  tableau$part_de_sigma2_pct <- round(100 * tableau$v_moyen / vgm$sigma2, 1)

  pepite <- mean(v[u <= 1])               # paires proches dans le temps
  loin   <- mean(v[u > 4])
  txt <- c(
    sprintf("%d paires de mesures intra-sujet ; variance totale sigma2 = %.4f.",
            length(v), vgm$sigma2),
    sprintf("Effet pépite (moyenne de v pour u <= 1 an) = %.4f, soit %.0f %% de sigma2 : c'est l'ordre de grandeur de l'erreur de mesure.",
            pepite, 100 * pepite / vgm$sigma2),
    sprintf("Écart sigma2 - pépite = %.4f (%.0f %%) : variance stable entre sujets, justifie un intercept aléatoire.",
            vgm$sigma2 - pepite, 100 * (vgm$sigma2 - pepite) / vgm$sigma2),
    sprintf("Pour u > 4 ans, v moyen = %.4f contre %.4f pour u <= 1 an : %s",
            loin, pepite,
            ifelse(loin > 1.2 * pepite,
                   "le variogramme monte avec l'écart de temps, donc les mesures d'un même sujet divergent avec le temps : cela plaide pour model = \"intslope\" plutôt que \"int\".",
                   "le variogramme est presque plat : un intercept aléatoire seul (model = \"int\") peut suffire.")),
    "Les dernières classes (grands u) contiennent peu de paires : leurs moyennes sont instables.")

  list(objet = vgm,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_resume_vargm(heart.vgm); res$tableau; cat(res$interpretation)
