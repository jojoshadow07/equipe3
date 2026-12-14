# Équipe 3 → Équipe 4 : comment appeler nos fonctions dans Shiny

Testé avec R 4.6.2, joineR 1.2.9, survival 3.8-12, nlme 3.1-171, shiny 1.x.

## 1. Chargement (depuis la racine du projet)

```r
source("equipe3/00_setup.R", chdir = TRUE, encoding = "UTF-8")          # paquets + toutes les fonctions e3_*
options(e3.objets_lents = FALSE)  # facultatif : démarrage en ~1 s au lieu de ~25 s
source("equipe3/00_objets_communs.R", chdir = TRUE, encoding = "UTF-8") # heart.valve.jd, fit.joint, (heart.vgm, fit.joint.se)
```

- `chdir = TRUE` est obligatoire : `00_setup.R` charge les fichiers du dossier `R/` avec un chemin relatif.
- Avec `options(e3.objets_lents = FALSE)`, `heart.vgm` (variogramme, ~20 s) et `fit.joint.se` (bootstrap, ~10 à 20 s) ne sont **pas** créés. Calculez-les à la demande (bouton) : `e3_jointSE()` et `variogram()`.
- Aucun fichier `e3_*.R` n'écrit sur le disque, ne fait de `setwd()` ni d'`install.packages()`.

## 2. Objets communs

| Objet | Classe | Créé par | Fonction | Utilisé par |
|---|---|---|---|---|
| `heart.valve.jd` | `jointdata` | Équipe 2 (sinon `00_objets_communs.R`) | `jointdata()` | toutes les fonctions sur heart.valve |
| `heart.vgm` | `vargm` | Équipe 2 (sinon `00_objets_communs.R`) | `variogram()` sur les résidus de `lm(log.lvmi ~ time + hs + age + sex)` | `e3_plot.vargm`, `e3_resume_vargm` |
| `fit.joint` | `joint` | Équipe 3, personne 1 | `joint(..., model = "intslope")` | presque toutes les fonctions e3_ |
| `fit.joint.se` | `data.frame` | Équipe 3, personne 2 | `jointSE(fit.joint, n.boot = 30)` | `e3_tidy.joint`, `e3_comparaison` |

`heart.valve.jd` doit contenir : `longitudinal` (num, time, log.lvmi), `survival` (num, fuyrs, status), `baseline` (num, age, hs, sex). `00_objets_communs.R` vérifie ces colonnes et s'arrête avec un message clair s'il en manque.

## 3. Format de retour

**Fonctions d'analyse** : toujours une liste

```r
list(objet = <objet R complet>,
     tableau = <data.frame prêt pour renderTable()>,
     interpretation = <texte, lignes séparées par "\n", pour renderText()/verbatimTextOutput()>,
     temps = <secondes>)
```

`e3_summary.joint()` ajoute `sortie` : le texte affiché par `summary()` (pour `renderPrint()` : `cat(res$sortie, sep = "\n")`).

**Fonctions graphiques** : dessinent en base R et renvoient `invisible(NULL)` → à mettre directement dans `renderPlot()`.

## 4. Liste des fonctions

| Fonction | Type | Arguments principaux (défaut) | Objets requis | `tableau` contient |
|---|---|---|---|---|
| `e3_joint()` | analyse | `data = heart.valve.jd`, `model = "intslope"`, `sepassoc = FALSE`, `comparer = TRUE` | heart.valve.jd | structures int / intslope / quad / intslope séparée : gamma, logLik, AIC, BIC, itérations, temps |
| `e3_summary.joint()` | analyse | `fit = fit.joint`, `variance = TRUE` | fit.joint | composantes de variance (variance et écart-type) |
| `e3_structure_joint()` | analyse | `fit = fit.joint` | fit.joint | composants de l'objet `joint` : classe, taille, rôle |
| `e3_tidy.joint()` | analyse | `fit = fit.joint`, `se = fit.joint.se`, `conf.int = TRUE`, `corriger = TRUE` | fit.joint (+ fit.joint.se) | une ligne par paramètre : estimation, SE, p, IC, HR (SE **corrigées**, voir §6) |
| `e3_glance.joint()` | analyse | `fits = list(reference = fit.joint)` | un ou plusieurs `joint` | une ligne par modèle : logLik, AIC, BIC, k |
| `e3_simjoint()` | analyse | `n = 500`, `n.rep = 1`, `seed = 2026` (+ vrais paramètres) | aucun | vrai / estimé / écart (+ écart-type Monte-Carlo si `n.rep > 1`) |
| `e3_jointSE()` | analyse (lente) | `fit = fit.joint`, `n.boot = 30`, `seed = 2026` | fit.joint | sortie de `jointSE()` : SE, p, IC 95 % |
| `e3_to.unbalanced()` | analyse | `data = mental` | aucun | dimensions large / long, NA |
| `e3_to.balanced()` | analyse | `data_large = mental`, `contre_exemple = TRUE` | aucun | dimensions de l'aller-retour + heart.valve |
| `e3_summarybal()` | analyse | `data = mental`, `groupe = "treat"` | aucun | par temps : n observés, % manquant, moyenne, variance, moyennes par groupe |
| `e3_subset.jointdata()` | analyse | `data = heart.valve.jd` | heart.valve.jd | décédés / censurés / tous : sujets, mesures, moyennes |
| `e3_sample.jointdata()` | analyse | `data = heart.valve.jd`, `size = 20`, `seed = 94561` | heart.valve.jd | complet / échantillon (+ temps de `joint()` si `size >= 30`) |
| `e3_summary.jointdata()` | analyse | `data = heart.valve.jd` | heart.valve.jd | sujets, variables, événements, censures, temps |
| `e3_resume_vargm()` | analyse | `vgm = heart.vgm` | heart.vgm | v moyen par classe d'écart de temps u |
| `e3_comparaison()` | analyse | `data = heart.valve.jd`, `fit = fit.joint`, `se = fit.joint.se`, `bonus = TRUE` | les trois | lme seul / Cox seul / conjoint côte à côte (+ Cox dépendant du temps) |
| `e3_plot.jointdata()` | graphique | `data = heart.valve.jd`, `Y.col = "log.lvmi"`, `lissage = TRUE` | heart.valve.jd | – |
| `e3_lines.jointdata()` | graphique | `mode = "statut"` ou `"echantillon"`, `size = 5`, `seed = 1` | heart.valve.jd | – |
| `e3_points.jointdata()` | graphique | `size = 4`, `seed = 7` | heart.valve.jd | – |
| `e3_plot.vargm()` | graphique | `vgm = heart.vgm`, `points = FALSE` | heart.vgm | – |

Temps mesurés (R 4.6.2, Windows) : tout est instantané sauf `e3_jointSE(n.boot = 30)` ≈ 10 à 20 s, `variogram()` ≈ 15 à 20 s, `e3_simjoint(n.rep = 20)` ≈ 40 s, `e3_joint(comparer = TRUE)` ≈ 2,5 s.

## 5. Mini exemple Shiny (2 appels : un graphique, un tableau + texte)

Testé avec `shiny::testServer()` : les trois sorties se calculent sans erreur.

```r
library(shiny)
source("equipe3/00_setup.R", chdir = TRUE, encoding = "UTF-8")
options(e3.objets_lents = FALSE)
source("equipe3/00_objets_communs.R", chdir = TRUE, encoding = "UTF-8")

ui <- fluidPage(
  titlePanel("Équipe 3 : modèle conjoint (joineR)"),
  sidebarLayout(
    sidebarPanel(
      selectInput("mode", "Trajectoires", c("statut", "echantillon")),
      numericInput("nboot", "n.boot pour jointSE", value = 20, min = 10, max = 200),
      actionButton("go_se", "Calculer les erreurs standards (bootstrap)")
    ),
    mainPanel(
      plotOutput("traj"),
      tableOutput("coef"),
      verbatimTextOutput("interp")
    )
  )
)

server <- function(input, output, session) {
  # Appel 1 : fonction graphique -> renderPlot
  output$traj <- renderPlot(e3_lines.jointdata(heart.valve.jd, mode = input$mode))

  # Appel 2 : fonction d'analyse -> renderTable + renderText
  se <- reactiveVal(NULL)
  observeEvent(input$go_se, {
    withProgress(message = "Bootstrap en cours...",
                 se(e3_jointSE(fit.joint, n.boot = input$nboot)$objet))
  })
  res <- reactive(e3_tidy.joint(fit.joint, se = se(), conf.int = !is.null(se())))
  output$coef <- renderTable(res()$tableau, digits = 4)
  output$interp <- renderText(res()$interpretation)
}

shinyApp(ui, server)
```

## 6. Pièges à connaître

- **Bug de `tidy()` dans joineR 1.2.9** : avec `se = jointSE(...)`, les covariables présentes dans les deux sous-modèles (ici hs, age, sex) reçoivent dans les lignes de survie la SE du sous-modèle longitudinal. Utilisez `e3_tidy.joint()` (correction par composante + nom), pas `tidy()` brut.
- `print(summary(fit.joint))` affiche toute la liste, données comprises : `summary()` affiche déjà le résumé et renvoie l'objet de façon invisible.
- `plot()` d'un `jointdata` refuse `ylab` (erreur « matched by multiple actual arguments ») : l'axe y s'appelle toujours « value ».
- `jointSE()` avec `n.boot < 100` émet un avertissement (normal). Pour le rapport final, viser 100 à 200 réplications (≈ 35 à 70 s).
