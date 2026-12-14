# R/e3_sample.jointdata.R - Personne 2 : sample.jointdata
# Tire au hasard 'size' sujets d'un objet jointdata (avec toutes leurs données).
# Usages : alléger un graphique (spaghetti lisible), ou réduire le temps d'un
# jointSE de test. ATTENTION : la valeur par défaut réelle est
# replace = FALSE (l'aide dit TRUE, mais la signature et le code disent FALSE).
# Avec replace = TRUE, les sujets sont renumérotés 1..size (c'est ce que fait
# jointSE pour son bootstrap).
# Renvoie list(objet, tableau, interpretation, temps).

e3_sample.jointdata <- function(data = heart.valve.jd, size = 20,
                                replace = FALSE, seed = 94561,
                                temps_joint = TRUE,
                                long.formula = log.lvmi ~ time + hs + age + sex,
                                surv.formula = Surv(fuyrs, status) ~ hs + age + sex) {
  debut <- proc.time()[["elapsed"]]
  set.seed(seed)
  ech <- sample.jointdata(data, size = size, replace = replace)

  # Colonne de statut = colonne 0/1 du bloc survie (sa position peut varier)
  est_01 <- vapply(data$survival, function(x) all(x %in% c(0, 1)), logical(1))
  statut <- names(data$survival)[est_01 & names(data$survival) != data$subj.col][1]
  decrire <- function(jd, nom) {
    data.frame(jeu = nom, sujets = nrow(jd$survival),
               mesures = nrow(jd$longitudinal),
               evenements = sum(jd$survival[[statut]] == 1),
               ids_exemple = paste(utils::head(jd$survival[[jd$subj.col]], 5), collapse = ", "),
               stringsAsFactors = FALSE)
  }
  tableau <- rbind(decrire(data, "complet"),
                   decrire(ech, sprintf("échantillon (size = %d, replace = %s)", size, replace)))

  txt <- sprintf("Échantillon de %d sujets sur %d (%d mesures, %d événements), graine %d : reproductible.",
                 tableau$sujets[2], tableau$sujets[1], tableau$mesures[2],
                 tableau$evenements[2], seed)

  if (temps_joint && size >= 30) {
    t_ech <- system.time(f_ech <- joint(ech, long.formula, surv.formula,
                                        model = "intslope"))[["elapsed"]]
    t_tot <- system.time(f_tot <- joint(data, long.formula, surv.formula,
                                        model = "intslope"))[["elapsed"]]
    tableau$temps_joint_s <- round(c(t_tot, t_ech), 2)
    tableau$gamma <- round(c(f_tot$coefficients$latent[1], f_ech$coefficients$latent[1]), 3)
    txt <- c(txt, sprintf("joint() : %.2f s sur l'échantillon contre %.2f s sur les données complètes ; gamma = %.3f contre %.3f. Un sous-échantillon sert à tester un code (ex. jointSE) rapidement, pas à conclure.",
                          t_ech, t_tot, tableau$gamma[2], tableau$gamma[1]))
  }
  if (replace) txt <- c(txt, "replace = TRUE : identifiants renumérotés 1..size, un même patient peut apparaître plusieurs fois.")

  list(objet = ech,
       tableau = tableau,
       interpretation = paste(txt, collapse = "\n"),
       temps = proc.time()[["elapsed"]] - debut)
}

# Exemple d'appel :
# res <- e3_sample.jointdata(heart.valve.jd, size = 20, seed = 94561)
# plot(res$objet, Y.col = "log.lvmi")
