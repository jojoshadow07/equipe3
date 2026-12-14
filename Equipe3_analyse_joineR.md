# Projet G – Équipe 3 : 16 fonctions de joineR et comparaison des modèles

Toutes les sorties chiffrées de ce document sont **réelles** : elles viennent de l'exécution de `run_equipe3.R` (R 4.6.2, joineR 1.2.9, Windows 11). Le journal complet est dans `sorties/sortie_run_equipe3.txt` et les figures dans `sorties/figures/`. Les graines aléatoires sont fixées : une nouvelle exécution redonne les mêmes chiffres (seuls les temps de calcul varient selon la machine).

**Vocabulaire utilisé partout**

- *Marqueur longitudinal* : variable mesurée plusieurs fois sur chaque patient (ici `log.lvmi`, le logarithme de l'indice de masse ventriculaire gauche, LVMI). Un LVMI élevé signifie un cœur épaissi (hypertrophie).
- *Événement* : le décès (`status = 1`) ; *censure* : patient perdu de vue ou vivant en fin de suivi (`status = 0`).
- *Effet aléatoire* : écart propre à un patient par rapport à la moyenne de son groupe (ex. un patient dont le LVMI est durablement au-dessus de la moyenne).
- *HR (hazard ratio, rapport de risques instantanés)* : exp(coefficient) dans un modèle de Cox. HR = 1,2 signifie un risque instantané multiplié par 1,2 (+20 %).
- *SE* : erreur standard (incertitude d'une estimation). *IC 95 %* : intervalle de confiance à 95 %.

---

## 1. Étape 0 : vérifications avant d'écrire

### 1.1 Versions

```
joineR 1.2.9 | survival 3.8.12 | nlme 3.1.171
R version 4.6.2 (2026-10-29 ucrt), Platform: x86_64-w64-mingw32/x64, Windows 11 x64
other attached packages: nlme_3.1-171  survival_3.8-12  joineR_1.2.9
loaded via a namespace: generics_0.1.4  statmod_1.5.2  lattice_0.23-1  Matrix_1.7-6
```

### 1.2 Signatures vérifiées avec `args()` et `getNamespaceInfo("joineR", "S3methods")`

| Fonction | Signature exacte (joineR 1.2.9) |
|---|---|
| `joint` | `joint(data, long.formula, surv.formula, model = c("intslope","int","quad"), sepassoc = FALSE, longsep = FALSE, survsep = FALSE, gpt = 3, lgpt = 10, max.it = 200, tol = 0.001, verbose = FALSE)` |
| `jointSE` | `jointSE(fitted, n.boot, gpt = 3, lgpt = 10, max.it = 200, tol = 0.001, print.detail = FALSE)` |
| `summary.joint` | `summary(object, variance = TRUE, ...)` |
| `tidy.joint` | `tidy(x, se = NULL, conf.int = FALSE, conf.level = 0.95, ...)` |
| `glance.joint` | `glance(x, ...)` |
| `simjoint` | `simjoint(n = 500, model = c("intslope","int","quad"), sepassoc = FALSE, ntms = 5, b1 = c(1,1,1,1), b2 = c(1,1), gamma = c(1,0.1), sigu, vare = 0.01, theta0 = -3, theta1 = 1, censoring = TRUE, censlam = exp(-3), truncation = FALSE, trunctime = max(ntms), gridstep = 0.01)` |
| `to.balanced` | `to.balanced(data, id.col, time.col, Y.col, other.col = NA)` |
| `to.unbalanced` | `to.unbalanced(data, id.col, times, Y.col, other.col = NA)` |
| `summarybal` | `summarybal(object, Y.col, times, use = "all.obs", na.rm, ...)` |
| `subset.jointdata` | `subset(x, subj.subset, ...)` |
| `sample.jointdata` | `sample.jointdata(x, size, replace = FALSE)` (fonction exportée, pas une méthode S3) |
| `summary.jointdata` | `summary(object, ...)` |
| `plot.jointdata` | `plot(x, Y.col, type, xlab, xlim = NULL, ylim = NULL, main = NA, pty, ...)` |
| `lines.jointdata` | `lines(x, Y.col, ...)` |
| `points.jointdata` | `points(x, Y.col, ...)` |
| `plot.vargm` | `plot(x, smooth = FALSE, bdw = NULL, follow.time = NULL, points = TRUE, ...)` |

`methods(class = "joint")` : `glance`, `summary`, `tidy`. `methods(class = "jointdata")` : `lines`, `plot`, `points`, `subset`, `summary`. `methods(class = "vargm")` : `plot`.

**tidy et glance** existent bien dans la version 1.2.9 (ajoutés dans cette version d'après `NEWS.md`). Les génériques `tidy()` et `glance()` viennent du paquet **generics** et sont ré-exportés par joineR : il n'est pas nécessaire de charger broom. `Surv()` est ré-exporté depuis survival.

### 1.3 Écarts constatés entre l'aide et le comportement réel

Chaque point a été vérifié en exécutant le code ou en lisant le code source de la fonction.

1. **Bug de `tidy.joint()` avec `se =`** : les SE sont reliées aux paramètres par leur nom seul. hs, age et sex sont dans les deux sous-modèles, donc les 3 lignes de survie reçoivent la SE et l'IC du sous-modèle longitudinal (voir 3.4). Corrigé dans `e3_tidy.joint()`.
2. **`?joint.object`** annonce `sigama.z`, `log.lik` et `sep.loglike` ; les vrais noms sont `sigma.z`, `loglik` et `sep.loglik`. L'aide dit que `sigma.z` est un « residual standard error » : c'est en fait une **variance** (`summary(variance = FALSE)` en prend la racine).
3. **`?sample.jointdata`** dit que `replace = TRUE` par défaut ; la signature et le code disent `replace = FALSE`.
4. **`?mental`** annonce 100 patients et `treat` codé 0/1 ; les données contiennent **150 patients** et `treat` codé **1, 2, 3** (50 par groupe).
5. **`?simjoint`** décrit `vare` comme un écart-type ; le code l'utilise comme une **variance** (`sqrt(vare) * rnorm()`). La valeur par défaut `gamma = c(1, 0.1)` déclenche un avertissement quand `sepassoc = FALSE` (il faut un seul gamma).
6. **`summary.joint()`** affiche le résumé puis renvoie l'objet de façon invisible. Il n'existe pas de méthode `print.summary.joint` : `print(summary(fit))` affiche toute la liste, données comprises.
7. **`plot.jointdata()`** fixe `ylab = "value"` : passer `ylab` provoque l'erreur `formal argument "ylab" matched by multiple actual arguments` (vérifié).
8. **`UniqueVariables()`** (fonction de l'équipe 2) ne garde pas l'ordre des colonnes demandé : `c("surv.time", "cens.ind")` donne `id, cens.ind, surv.time`. Il ne faut donc pas repérer le statut par sa position.
9. **`variogram()`** a un coût quadratique (boucle sur toutes les paires de sujets) : environ 15 à 20 s sur heart.valve (988 mesures).
10. **`?heart.valve`** décrit `hs` comme un code 1/0 ; dans les données, c'est un facteur à deux modalités : `Homograft` (référence) et `Stentless valve`.

---

## 2. Contrat d'objets avec l'équipe 2

| Nom de l'objet | Classe | Créé par | Fonction qui le crée | Utilisé par |
|---|---|---|---|---|
| `heart.valve.jd` | `jointdata` | Équipe 2 (à défaut : `00_objets_communs.R`) | `jointdata()` + `UniqueVariables()` | P1 (joint), P2 (subset, sample, summary), P3 (graphiques, comparaison) |
| `heart.vgm` | `vargm` | Équipe 2 (à défaut : `00_objets_communs.R`) | `variogram()` | P3 (`plot.vargm`, lecture du variogramme) |
| `fit.joint` | `joint` | Équipe 3, personne 1 | `joint(..., model = "intslope")` | P1, P2 (`jointSE`), P3 (comparaison) |
| `fit.joint.se` | `data.frame` | Équipe 3, personne 2 | `jointSE(fit.joint, n.boot = 30)` | P1 (`tidy`), P3 (comparaison) |

**Contenu attendu de `heart.valve.jd`** (comme dans les exemples de l'aide de joineR) :

- `longitudinal` : `num`, `time`, `log.lvmi` (988 lignes) ;
- `survival` : `num`, `fuyrs`, `status` (256 lignes) ;
- `baseline` : `num`, `age`, `hs`, `sex` (256 lignes) ;
- `id.col = "num"`, `time.col = "time"`.

`00_objets_communs.R` crée chaque objet seulement s'il n'existe pas déjà (`if (!exists("heart.valve.jd")) ...`). Il vérifie ensuite ces colonnes et s'arrête avec un message clair s'il en manque. Notre travail tourne donc avant comme après la livraison de l'équipe 2.

**`heart.vgm` est calculé sur des résidus**, pas sur les mesures brutes. Ce sont les résidus d'un modèle de moyenne par moindres carrés : `lm(log.lvmi ~ time + hs + age + sex)`. Le variogramme sert à étudier la structure de **variance et de corrélation** : il faut d'abord retirer la tendance moyenne, sinon elle se mélange à la variabilité. Sur les mesures brutes, on obtiendrait sigma2 = 0,142 au lieu de 0,135.

**Choix des jeux de données**

| Fonction(s) | Jeu | Raison |
|---|---|---|
| joint, jointSE, summary, tidy, glance, subset, sample, summary.jointdata, graphiques, comparaison | `heart.valve` | Un marqueur répété (log.lvmi) et une survie (54 décès sur 256 patients) : c'est l'exemple de référence de l'aide de joineR, et un ajustement prend moins d'une seconde. |
| to.unbalanced, to.balanced, summarybal | `mental` | Seul jeu **équilibré** : 6 temps fixes (semaines 0, 1, 2, 4, 6, 8), une colonne par temps. |
| simjoint | données simulées | La fonction crée ses propres données. |
| (non utilisés) | `liver`, `epileptic`, `aids` | `epileptic` a deux causes de sortie (risques concurrents) : joint() passerait à un autre modèle. `liver` est plus lourd (488 sujets, la vignette prévoit `max.it = 1000`). Ces jeux restent à l'équipe 2 pour la description. |

---

## 3. Personne 1 : modèle conjoint

### 3.1 `joint()`

**1. À quoi elle sert.** `joint()` ajuste un **modèle conjoint** : un modèle linéaire mixte pour le marqueur répété et un modèle de Cox pour le temps jusqu'au décès, estimés **ensemble**. Les deux sous-modèles partagent les mêmes effets aléatoires (association latente). C'est utile quand la sortie d'étude (ici le décès) dépend du niveau du marqueur : une analyse séparée serait alors biaisée. L'estimation se fait par maximum de vraisemblance avec l'algorithme EM (Expectation-Maximisation) ; les effets aléatoires sont intégrés par quadrature de Gauss-Hermite.

**Le modèle (Henderson, Diggle et Dobson 2000 ; Wulfsohn et Tsiatis 1997).** Pour le patient $i$ mesuré au temps $t_{ij}$ :

*Sous-modèle longitudinal (modèle linéaire mixte)*
$$Y_{ij} = \underbrace{\beta_{10} + \beta_{11}\, t_{ij} + \beta_{12}\,\text{hs}_i + \beta_{13}\,\text{age}_i + \beta_{14}\,\text{sex}_i}_{\text{effets fixes } x_{1i}(t)^\top\beta_1} + \underbrace{U_{0i} + U_{1i}\, t_{ij}}_{W_{1i}(t_{ij})} + \varepsilon_{ij}$$
avec $(U_{0i}, U_{1i}) \sim N(0, \Sigma_u)$ (effets aléatoires) et $\varepsilon_{ij} \sim N(0, \sigma_z^2)$ (erreur de mesure).

*Sous-modèle de survie (Cox, risque de base non spécifié)*
$$\lambda_i(t) = \lambda_0(t)\, \exp\{\beta_{21}\,\text{hs}_i + \beta_{22}\,\text{age}_i + \beta_{23}\,\text{sex}_i + W_{2i}(t)\}$$
$\lambda_0(t)$ n'a pas de forme imposée : il est estimé de façon non paramétrique, avec un saut à chaque temps de décès.

*Association latente* : $W_{2i}(t) = \gamma\, W_{1i}(t) = \gamma\,(U_{0i} + U_{1i}\, t)$.

$\gamma$ mesure le lien entre les deux processus. Si $\gamma = 0$, les deux modèles sont indépendants et reviennent aux analyses séparées. Si $\gamma > 0$, un patient dont la trajectoire latente est au-dessus de la moyenne de son groupe a un risque de décès plus élevé.

**Les 3 structures (`model =`) et `sepassoc`**

| `model` | $W_{1i}(t)$ | Idée |
|---|---|---|
| `"int"` | $U_{0i}$ | Chaque patient a son niveau propre, constant dans le temps. |
| `"intslope"` (défaut) | $U_{0i} + U_{1i} t$ | Niveau **et** pente propres à chaque patient. |
| `"quad"` | $U_{0i} + U_{1i} t + U_{2i} t^2$ | Ajoute une courbure propre à chaque patient. |

- `sepassoc = FALSE` (association proportionnelle) : un seul $\gamma$, $W_{2i}(t) = \gamma\, W_{1i}(t)$.
- `sepassoc = TRUE` (association séparée) : un $\gamma$ par effet aléatoire, $W_{2i}(t) = \gamma_0 U_{0i} + \gamma_1 U_{1i} t$. Le niveau et la pente peuvent alors agir différemment sur le risque.

**2. Signature et arguments clés**

| Argument | Rôle | Valeur utilisée ici |
|---|---|---|
| `data` | objet `jointdata` | `heart.valve.jd` |
| `long.formula` | marqueur ~ covariables du modèle mixte | `log.lvmi ~ time + hs + age + sex` |
| `surv.formula` | `Surv(temps, statut)` ~ covariables du Cox | `Surv(fuyrs, status) ~ hs + age + sex` |
| `model` | structure des effets aléatoires | `"intslope"` (référence) ; comparé à `"int"` et `"quad"` |
| `sepassoc` | association séparée | `FALSE` (référence), `TRUE` en comparaison |
| `longsep`, `survsep` | renvoyer aussi les modèles séparés | `FALSE` (on ajuste `lme` et `coxph` à part, section 5.5) |
| `gpt` | points de quadrature de Gauss-Hermite | 3 (vérifié stable, voir point 8) |
| `max.it`, `tol` | nombre maximal d'itérations EM, tolérance | 200, 0,001 |

**3. Ce qu'elle renvoie.** Un objet de classe `"joint"` : une liste de 15 composants (détaillés en 3.2).

**4. Prérequis.** `heart.valve.jd` (équipe 2, ou `00_objets_communs.R`), paquets joineR et survival chargés.

**5. Exemple reproductible**

```r
fit.joint <- joint(data = heart.valve.jd,
                   long.formula = log.lvmi ~ time + hs + age + sex,
                   surv.formula = Surv(fuyrs, status) ~ hs + age + sex,
                   model = "intslope")
fit_int   <- joint(heart.valve.jd, log.lvmi ~ time + hs + age + sex,
                   Surv(fuyrs, status) ~ hs + age + sex, model = "int")
fit_sep   <- joint(heart.valve.jd, log.lvmi ~ time + hs + age + sex,
                   Surv(fuyrs, status) ~ hs + age + sex, model = "intslope", sepassoc = TRUE)
# Version au format commun (ajuste et compare les 4 variantes) :
res <- e3_joint(heart.valve.jd, model = "intslope", comparer = TRUE)
```

**6. Sortie obtenue** (`e3_joint()$tableau`)

```
 structure sepassoc                              gamma  logLik    AIC    BIC iterations convergence temps_s
  intslope    FALSE                    gamma_0 = 1.311 -394.71 813.42 855.96         16        TRUE    0.34
       int    FALSE                    gamma_0 = 1.703 -417.80 857.59 896.59         10        TRUE    0.10
      quad    FALSE                    gamma_0 = 1.439 -382.42 790.84 836.92         18        TRUE    1.60
  intslope     TRUE gamma_0 = 1.425 ; gamma_1 = -0.955 -392.41 810.82 856.91         20        TRUE    0.42
```

Coefficients du modèle de référence (`summary(fit.joint)`, en 3.3) :

```
Longitudinal: (Intercept) 5.0579  time -0.00718  hsStentless valve 0.0663  age -0.000295  sex -0.1743
Survival:     hsStentless valve 0.1796  age 0.1037  sex -0.0178
Latent association: gamma_0 1.310768
Variance components: U_0 0.105436  U_1 0.001747  Residual 0.037131
```

Les SE et IC de ces coefficients viennent de `jointSE()` (section 4.1).

**7. Interprétation**

- **Association γ = 1,311** (SE bootstrap 0,505, IC 95 % [0,409 ; 2,098], p = 0,0095) : l'IC exclut 0. Un LVMI latent plus élevé que prévu par les covariables va avec un risque de décès plus élevé. +0,1 sur log(LVMI), soit environ +10,5 % de LVMI, multiplie le risque instantané par exp(0,1 × 1,311) = **1,14**. Un patient situé un écart-type au-dessus de la moyenne sur l'intercept aléatoire (√0,1054 = 0,325) a un risque multiplié par **1,53**. Cliniquement : une hypertrophie ventriculaire qui persiste après le remplacement valvulaire est un signal de mauvais pronostic.
- **Effets fixes longitudinaux** :
  - `sex` = −0,174 (p = 0,0002) : à âge et valve égaux, le LVMI des femmes (sex = 1) est plus bas d'environ 16 % (exp(−0,174) = 0,84).
  - `time` = −0,0072 par an (IC [−0,013 ; 0,003], p = 0,11) : légère baisse moyenne du LVMI (−0,7 %/an, régression de la masse ventriculaire après chirurgie), non significative.
  - `hs` (+0,066) et `age` (≈ 0) : non significatifs.
- **Effets sur la survie** :
  - `age` : HR = exp(0,1037) = **1,11 par année** (IC [1,06 ; 1,14]), soit ×2,8 pour 10 ans d'écart. C'est le facteur de risque le plus net.
  - `hs` : HR 1,20 (IC [0,76 ; 2,48]) et `sex` : HR 0,98 → non significatifs.
- **Comparaison des structures** :
  - `int` est nettement moins bon que `intslope` (AIC 857,6 contre 813,4). Les patients n'évoluent pas tous au même rythme, ce que confirme le variogramme (5.4).
  - L'association séparée améliore un peu l'ajustement (rapport de vraisemblance LR = 4,60, 1 ddl, p = 0,032). Mais γ₁ = −0,955 est difficile à interpréter : la pente aléatoire a un très petit écart-type (0,042 par an) et elle est corrélée négativement à l'intercept (−0,39). Sans SE bootstrap pour ce modèle, nous ne concluons pas sur γ₁.
  - `quad` a le plus petit AIC (790,8) et BIC (836,9). Nous gardons pourtant `intslope` comme modèle de référence, pour trois raisons. (1) La moitié des patients ont 3 mesures ou moins : 51 n'en ont qu'une, ce qui identifie mal 3 effets aléatoires par patient. (2) Le terme $U_{2i}t^2$ n'a pas d'interprétation clinique simple. (3) C'est la structure de l'exemple de référence de joineR. Le modèle `quad` peut être présenté comme analyse de sensibilité : γ reste du même signe et du même ordre (1,44).

**8. Pièges et limites**

- **Stabilité numérique vérifiée** : `gpt = 3, 5, 7` donnent exactement γ = 1,3108 et logLik = −394,711. Les 3 points de quadrature suffisent ici.
- Vérifier `fit$convergence` (TRUE ici en 16 itérations). Sinon, augmenter `max.it`.
- Un statut à 3 modalités (0, 1, 2) fait basculer `joint()` en modèle à **risques concurrents**, sans message. Bien coder `status` en 0/1.
- Un facteur (ici `hs`) donne un coefficient par modalité non référence (`hsStentless valve` ; la référence est `Homograft`).
- `joint()` ne donne **aucune SE** : il faut `jointSE()`.
- Temps de calcul (réels) : `int` 0,10 s, `intslope` 0,34 s, `quad` 1,6 s.

**9. Format commun Shiny.** `e3_joint(data, long.formula, surv.formula, model, sepassoc, comparer)` → `list(objet = fit, tableau = comparaison des structures, interpretation, temps)`. Dans Shiny : `renderTable(e3_joint(model = input$model)$tableau)`.

### 3.2 Structure de l'objet de classe `"joint"`

Composants réels (`names(fit.joint)`, vérifiés), avec `e3_structure_joint()` :

| Composant | Classe | Taille | Rôle |
|---|---|---|---|
| `coefficients` | list | 3 | `fixed$longitudinal` (β₁, data.frame 5 × 1), `fixed$survival` (β₂, vecteur de 3), `random` (prédictions BLUP des effets aléatoires, 256 × 2), `latent` (γ) |
| `sigma.z` | numeric | 1 | **variance** résiduelle σ²_z = 0,0371 (écart-type 0,193) |
| `sigma.u` | random.effects | 2 × 2 | matrice Σ_u : Var(U₀) = 0,1054, Var(U₁) = 0,00175, Cov = −0,0052 (corrélation −0,39) |
| `hazard` | numeric | 53 | risque de base estimé à chacun des 53 temps de décès distincts (54 décès, dont 2 au même temps) |
| `loglik` | list | 3 | `jointlhood` = −394,71 = `jointy` (−104,52, part longitudinale) + `jointn` (−290,19, part survie) |
| `numIter` | integer | 1 | 16 itérations EM |
| `convergence` | logical | 1 | TRUE |
| `model` | character | 1 | `"intslope"` |
| `sepassoc` | logical | 1 | FALSE |
| `sepests` | list | 2 | estimations des modèles séparés si `longsep`/`survsep = TRUE`, sinon le message `"No separate results requested"` |
| `compRisk` | logical | 1 | FALSE (une seule cause d'événement) |
| `sep.loglik` | list | 3 | `sepy` = −104,45 : log-vraisemblance du modèle mixte seul |
| `formulae` | list | 2 | `lformula`, `sformula` |
| `data` | jointdata | 6 | les données utilisées (`jointSE` s'en sert pour le bootstrap) |
| `call` | call | 5 | l'appel |

Effets aléatoires prédits (BLUP : meilleure prédiction linéaire sans biais) pour les 5 premiers sujets :

```
            U_0          U_1
22  -0.09684756  0.004784569
119  0.28142811 -0.013800242
99   0.09193021 -0.004421641
155  0.28891454 -0.014307251
163  0.56595067 -0.025826393
```

Le sujet 163 a un LVMI latent bien au-dessus de la moyenne (+0,57 sur l'échelle log, soit ×1,76), avec une pente un peu négative. C'est le profil « hypertrophie élevée qui régresse ».

### 3.3 `summary.joint`

**1. À quoi elle sert.** Afficher un résumé lisible du modèle ajusté : appel, log-vraisemblance, effets fixes des deux sous-modèles, γ, composantes de variance, convergence, nombres d'observations et de sujets.

**2. Signature et arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `object` | objet `joint` | `fit.joint` |
| `variance` | variances (`TRUE`) ou écarts-types (`FALSE`) | les deux sont montrés |

**3. Ce qu'elle renvoie.** Elle **affiche** le résumé (`cat`) et renvoie de façon invisible un objet de classe `"summary.joint"`. C'est l'objet `joint` complet plus `nobs` (988) et `ngrps` (256).

**4. Prérequis.** `fit.joint` (personne 1).

**5. Exemple**

```r
summary(fit.joint)                    # variances
summary(fit.joint, variance = FALSE)  # écarts-types
res <- e3_summary.joint(fit.joint)    # format commun : res$sortie = texte affiché
```

**6. Sortie obtenue**

```
Random effects joint model
 Data: heart.valve.jd
 Log-likelihood: -394.7107

Longitudinal sub-model fixed effects: log.lvmi ~ time + hs + age + sex
(Intercept)        5.0579074802
time              -0.0071768839
hsStentless valve  0.0662528261
age               -0.0002948134
sex               -0.1742589251

Survival sub-model fixed effects: Surv(fuyrs, status) ~ hs + age + sex
hsStentless valve  0.17964988
age                0.10369477
sex               -0.01784165

Latent association:
gamma_0 1.310768

Variance components:
        U_0         U_1    Residual
0.105435956 0.001746982 0.037131103

Convergence at iteration: 16
Number of observations: 988
Number of groups: 256
```

Avec `variance = FALSE` : `U_0 0.32470903  U_1 0.04179691  Residual 0.19269433` et la note « the above are standard deviations ».

**7. Interprétation**

- Au temps 0, **74 %** de la variance d'une mesure vient de différences stables entre patients : 0,1054 / (0,1054 + 0,0371). Les mesures d'un même patient sont donc fortement corrélées, ce qui justifie les effets aléatoires.
- L'erreur de mesure a un écart-type de 0,193 sur l'échelle log : deux mesures du même patient le même jour peuvent différer d'environ 20 %.
- L'écart-type de la pente aléatoire (0,042 par an) est grand devant la pente moyenne (−0,007 par an). Certains patients voient leur LVMI baisser nettement, d'autres augmenter.

**8. Pièges.** Pas de SE ni de p-valeur dans `summary()`. `print(summary(fit))` affiche toute la liste, données comprises : écrire seulement `summary(fit)`. Dans Shiny, capturer le texte avec `capture.output()` (fait dans `e3_summary.joint()$sortie`).

**9. Format commun Shiny.** `e3_summary.joint(fit, variance)` → `tableau` (composantes de variance et écarts-types) et `sortie` (texte). Exemple : `renderPrint(cat(e3_summary.joint()$sortie, sep = "\n"))`.

### 3.4 `tidy.joint`

**1. À quoi elle sert.** Mettre tous les paramètres dans un `data.frame` « rangé » (convention du paquet broom) : une ligne par paramètre, avec les colonnes `component`, `term`, `estimate`, `std.error`, `statistic`, `p.value` (+ `conf.low`, `conf.high`). Ce tableau s'affiche directement avec `renderTable()` dans Shiny ou `xtable()` dans LaTeX.

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `x` | objet `joint` | `fit.joint` |
| `se` | `data.frame` renvoyé par `jointSE()` | `fit.joint.se` |
| `conf.int` | ajouter les bornes d'IC (si `se` est fourni) | `TRUE` |
| `conf.level` | niveau des IC (doit correspondre à `jointSE`) | 0,95 |

**3. Ce qu'elle renvoie.** Un `data.frame` de 12 lignes ici : 5 longitudinales, 3 de survie, 1 d'association, 3 variances. Sans `se`, les colonnes `std.error`, `statistic` et `p.value` valent NA.

**4. Prérequis.** `fit.joint` (P1) et `fit.joint.se` (P2).

**5. Exemple**

```r
tidy(fit.joint)                                       # sans SE
tidy(fit.joint, se = fit.joint.se, conf.int = TRUE)   # avec SE : BUG (voir 8)
e3_tidy.joint(fit.joint, se = fit.joint.se)$tableau   # version corrigée + HR
```

**6. Sortie obtenue.** Sortie **brute** de joineR, lignes de survie (fausses) :

```
     survival hsStentless valve  0.1796498775    0.0418  4.2978440  0.1132  -0.0146  0.1283
     survival               age  0.1036947660    0.0017 60.9969212  0.8659  -0.0041  0.0030
     survival               sex -0.0178416485    0.0474 -0.3764061  0.0002  -0.2716 -0.0932
```

Ces SE (0,0418 ; 0,0017 ; 0,0474) sont celles des lignes **longitudinales** du même nom. Version **corrigée** (`e3_tidy.joint`) :

```
    component              term   estimate std.error statistic p.value conf.low conf.high     HR  HR.low HR.high
 longitudinal       (Intercept)  5.0579074    0.1076  47.0066  0.0000   4.8468    5.2848     NA      NA      NA
 longitudinal              time -0.0071769    0.0045  -1.5949  0.1069  -0.0129    0.0029     NA      NA      NA
 longitudinal hsStentless valve  0.0662528    0.0418   1.5850  0.1132  -0.0146    0.1283     NA      NA      NA
 longitudinal               age -0.0002948    0.0017  -0.1734  0.8659  -0.0041    0.0030     NA      NA      NA
 longitudinal               sex -0.1742589    0.0474  -3.6763  0.0002  -0.2716   -0.0932     NA      NA      NA
     survival hsStentless valve  0.1796499    0.3459   0.5194  0.6035  -0.2698    0.9089 1.1968  0.7635  2.4816
     survival               age  0.1036948    0.0203   5.1081  0.0000   0.0598    0.1347 1.1093  1.0616  1.1442
     survival               sex -0.0178416    0.2612  -0.0683  0.9455  -0.4650    0.4887 0.9823  0.6281  1.6302
  association           gamma_0  1.3107676    0.5053   2.5940  0.0095   0.4093    2.0980 3.7090  1.5058  8.1499
     variance               U_0  0.1054360    0.0133       NA      NA   0.0758    0.1237     NA      NA      NA
     variance               U_1  0.0017470    0.0003       NA      NA   0.0012    0.0021     NA      NA      NA
     variance          Residual  0.0371311    0.0036       NA      NA   0.0315    0.0442     NA      NA      NA
```

**7. Interprétation.** Le bug n'est pas anodin. Avec la sortie brute, `age` aurait une p-valeur de 0,87 sur la survie (non significatif) et `sex` une p-valeur de 0,0002 (très significatif). Avec les bonnes SE, c'est l'inverse : **age** est le facteur de risque significatif (p < 0,0001, HR 1,11 par an) et `sex` ne l'est pas (p = 0,95). Les paramètres significatifs à 5 % sont : l'intercept et `sex` (longitudinal), `age` (survie) et γ (association).

**8. Pièges**

- Bug d'appariement des SE dans joineR 1.2.9 : il apparaît dès qu'une covariable est dans les deux sous-modèles. Toujours utiliser `e3_tidy.joint()`, ou vérifier ligne à ligne contre `fit.joint.se`.
- `conf.int = TRUE` sans `se` n'ajoute rien.
- Pas de p-valeur pour les variances (normal).
- Le générique vient de **generics** (pas besoin de charger broom).

**9. Format commun Shiny.** `e3_tidy.joint(fit, se, conf.int, corriger = TRUE)` → `tableau` corrigé (avec HR) ; `objet$tidy_joineR` garde la sortie brute. Exemple : `renderTable(e3_tidy.joint()$tableau, digits = 4)`.

### 3.5 `glance.joint`

**1. À quoi elle sert.** Résumer un modèle en **une ligne** : log-vraisemblance, AIC, BIC, nombre d'observations et de sujets, convergence, itérations. C'est pratique pour comparer plusieurs modèles dans un même tableau (Shiny ou rapport).

**2. Arguments.** `x` : un objet `joint`. `e3_glance.joint(fits = list(...))` empile plusieurs modèles.

**3. Ce qu'elle renvoie.** Un `data.frame` d'une ligne : `logLik`, `AIC`, `BIC`, `nobs`, `nsubj`, `convergence`, `iter`.

**4. Prérequis.** Un ou plusieurs objets `joint` ajustés sur les **mêmes données**.

**5. Exemple**

```r
glance(fit.joint)
fits <- lapply(c(int = "int", intslope = "intslope", quad = "quad"), function(m)
  joint(heart.valve.jd, log.lvmi ~ time + hs + age + sex,
        Surv(fuyrs, status) ~ hs + age + sex, model = m))
e3_glance.joint(fits)$tableau
```

**6. Sortie obtenue**

```
   modele    logLik      AIC      BIC nobs nsubj convergence iter  k
      int -417.7955 857.5910 896.5880  988   256        TRUE   10 11
 intslope -394.7107 813.4214 855.9636  988   256        TRUE   16 12
     quad -382.4181 790.8362 836.9235  988   256        TRUE   18 13
```

**7. Interprétation.** Chaque structure plus riche améliore la log-vraisemblance (+23 points de int à intslope, +12 de intslope à quad) bien plus que la pénalité de 2 par paramètre ajouté. AIC et BIC classent donc quad > intslope > int. Voir 3.1 (point 7) pour le choix de intslope comme référence malgré tout.

**8. Pièges.** Formule lue dans le code de joineR :

- k = nb d'effets fixes + nb de γ + nb de variances des effets aléatoires + 1 (résiduelle) ; AIC = −2 logLik + 2k ; BIC = −2 logLik + k log(**nombre de sujets**).
- Les covariances entre effets aléatoires et le risque de base ne sont **pas** comptés dans k : l'AIC sous-pénalise un peu `intslope` et `quad`.
- Ne jamais comparer des AIC calculés sur des données différentes (par exemple après `subset()`).

**9. Format commun Shiny.** `e3_glance.joint(fits = list(nom = fit, ...))` → `tableau` (une ligne par modèle, avec k). Exemple : `renderTable(e3_glance.joint(list(int = f1, intslope = f2))$tableau)`.

### 3.6 `simjoint`

**1. À quoi elle sert.** Simuler des données longitudinales et de survie à partir d'un modèle conjoint dont **on connaît les vrais paramètres**. On réajuste ensuite `joint()` et on vérifie que l'estimateur retrouve ces valeurs. C'est une **validation par simulation** de la méthode.

**2. Arguments**

| Argument | Rôle (lu dans le code) | Valeur |
|---|---|---|
| `n` | nombre de sujets | 500 |
| `model` | structure | `"intslope"` |
| `ntms` | nombre de temps de mesure (0, 1, …, ntms − 1) | 6 |
| `b1` | effets fixes longitudinaux : intercept, covariable continue, covariable binaire, temps | (1 ; 0,5 ; −0,5 ; 0,2) |
| `b2` | effets sur la survie : covariable continue, covariable binaire | (0,5 ; −0,5) |
| `gamma` | association (longueur 1 si `sepassoc = FALSE`) | 0,5 |
| `sigu` | matrice de variance de (U₀, U₁) | diag(0,5 ; 0,05) |
| `vare` | **variance** de l'erreur de mesure | 0,1 |
| `theta0`, `theta1` | risque de base de Gompertz : λ₀(t) = exp(θ₀ + θ₁ t) | −4 ; 0,3 |
| `censoring`, `censlam` | censure exponentielle indépendante | TRUE, exp(−3) |

**3. Ce qu'elle renvoie.** Une liste de 2 `data.frame` :

- `longitudinal` : `id`, `Y`, `time`, `intercept`, `ctsxl`, `binxl`, `ltime` ;
- `survival` : `id`, `survtime`, `cens`, `ctsx`, `binx`.

**4. Prérequis.** Aucun (données simulées). Conversion nécessaire avant `joint()` : `jointdata()` attend l'ordre identifiant, temps, mesure, et les covariables de base dans `baseline`.

**5. Exemple**

```r
set.seed(2026)
sim <- simjoint(n = 500, model = "intslope", ntms = 6, b1 = c(1, 0.5, -0.5, 0.2),
                b2 = c(0.5, -0.5), gamma = 0.5, sigu = diag(c(0.5, 0.05)),
                vare = 0.1, theta0 = -4, theta1 = 0.3)
str(sim)
sim.jd <- jointdata(longitudinal = sim$longitudinal[, c("id", "time", "Y")],
                    survival     = sim$survival[, c("id", "survtime", "cens")],
                    baseline     = sim$survival[, c("id", "ctsx", "binx")],
                    id.col = "id", time.col = "time")
fit.sim <- joint(sim.jd, Y ~ ctsx + binx + time, Surv(survtime, cens) ~ ctsx + binx,
                 model = "intslope")
# Format commun : 1 jeu, puis 20 jeux pour mesurer le biais
e3_simjoint(n = 500, n.rep = 1,  seed = 2026)
e3_simjoint(n = 500, n.rep = 20, seed = 2026)
```

**6. Sortie obtenue**

```
List of 2
 $ longitudinal:'data.frame':	2541 obs. of  7 variables: id, Y, time, intercept, ctsxl, binxl, ltime
 $ survival    :'data.frame':	500 obs. of  5 variables: id, survtime, cens, ctsx, binx
66% experienced event
```

Un jeu simulé :

```
         parametre  vrai  estime   ecart ecart_relatif_pct
 long: (Intercept)  1.00  0.9619 -0.0381              -3.8
        long: ctsx  0.50  0.5068  0.0068               1.4
        long: binx -0.50 -0.4897  0.0103              -2.1
        long: time  0.20  0.2110  0.0110               5.5
        surv: ctsx  0.50  0.4683 -0.0317              -6.3
        surv: binx -0.50 -0.4853  0.0147              -2.9
           gamma_0  0.50  0.4698 -0.0302              -6.0
          Var(U_0)  0.50  0.4959 -0.0041              -0.8
          Var(U_1)  0.05  0.0509  0.0009               1.9
   Var(résiduelle)  0.10  0.0965 -0.0035              -3.5
```

20 jeux simulés (36,8 s) :

```
         parametre  vrai  estime   ecart ecart_relatif_pct ecart_type_MC
 long: (Intercept)  1.00  0.9888 -0.0112              -1.1        0.0346
        long: ctsx  0.50  0.5023  0.0023               0.5        0.0246
        long: binx -0.50 -0.4718  0.0282              -5.6        0.0495
        long: time  0.20  0.1983 -0.0017              -0.8        0.0091
        surv: ctsx  0.50  0.5160  0.0160               3.2        0.0484
        surv: binx -0.50 -0.4847  0.0153              -3.1        0.1257
           gamma_0  0.50  0.5117  0.0117               2.3        0.0448
          Var(U_0)  0.50  0.5018  0.0018               0.4        0.0406
          Var(U_1)  0.05  0.0515  0.0015               3.0        0.0044
   Var(résiduelle)  0.10  0.0986 -0.0014              -1.4        0.0034
```

**7. Interprétation**

- Sur un seul jeu, l'écart relatif médian est de 3,2 %. Ces écarts mélangent biais et hasard de l'échantillon.
- Sur 20 jeux, l'écart moyen (le biais) est inférieur à 3,5 % pour 9 paramètres sur 10. **γ est retrouvé sans biais visible** : 0,512 pour 0,5, avec un écart-type Monte-Carlo de 0,045, donc un écart de 0,012 bien inférieur à l'erreur Monte-Carlo (0,045/√20 = 0,010 ; écart ≈ 1,2 erreur).
- Seul l'effet longitudinal de `binx` montre un écart de −0,028, soit 2,5 erreurs Monte-Carlo (0,0495/√20 = 0,011). Avec 10 paramètres testés, un tel écart peut venir du hasard ; il faudrait plus de répétitions pour conclure.
- Conclusion : sur ce scénario, `joint()` estime correctement les paramètres, y compris l'association.

**8. Pièges**

- `gamma` doit être de longueur 1 quand `sepassoc = FALSE` (sinon avertissement).
- `vare` est une variance.
- Le message « 66% experienced event » s'enlève avec `suppressMessages()`.
- Les colonnes `ctsxl`/`binxl` du bloc longitudinal sont des copies : on prend les covariables dans `survival` pour la partie `baseline`.
- Le risque de base simulé est de Gompertz, alors que `joint()` l'estime de façon non paramétrique : θ₀ et θ₁ ne sont pas estimés.
- Le pourcentage d'événements dépend fortement de θ₀ et θ₁ : il faut le vérifier.

**9. Format commun Shiny.** `e3_simjoint(n, ntms, b1, b2, gamma, sigu, vare, theta0, theta1, n.rep, seed)` → `tableau` vrai / estimé / écart. Exemple : `renderTable(e3_simjoint(n = input$n, seed = input$seed)$tableau)`.

---

## 4. Personne 2 : erreurs standards et manipulation des données

### 4.1 `jointSE()`

**1. À quoi elle sert.** Calculer les SE, les IC à 95 % et les p-valeurs du modèle conjoint. `joint()` ne les donne pas : l'algorithme EM fournit les estimations, mais pas directement la matrice d'information (dérivées secondes de la vraisemblance). Son calcul analytique est difficile ici, car le risque de base non paramétrique ajoute un paramètre par temps de décès. On passe donc par le **bootstrap** :

1. tirer 256 patients **avec remise**, chacun avec toutes ses mesures et sa survie (bootstrap par sujet, qui respecte la corrélation intra-sujet) ;
2. réajuster `joint()` sur cet échantillon ;
3. répéter `n.boot` fois. SE = écart-type des estimations ; IC = quantiles 2,5 % et 97,5 % (méthode des percentiles) ; p-valeur de Wald = 2Φ(−|estimation / SE|).

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `fitted` | objet `joint` | `fit.joint` |
| `n.boot` | nombre de réplications | 30 (démonstration) |
| `gpt`, `lgpt`, `max.it`, `tol` | réglages de `joint()` pour chaque réplication | défauts |
| `print.detail` | afficher chaque réplication | FALSE |

**3. Ce qu'elle renvoie.** Un `data.frame` à 7 colonnes : `Component` (remplie seulement en tête de bloc), `Parameter`, `Estimate`, `SE`, `p-value`, `95%Lower`, `95%Upper`.

**4. Prérequis.** `fit.joint` (P1). Fixer la graine avec `set.seed()` pour la reproductibilité.

**5. Exemple**

```r
set.seed(2026)
temps <- system.time(fit.joint.se <- jointSE(fitted = fit.joint, n.boot = 30))
fit.joint.se; temps
e3_jointSE(fit.joint, n.boot = 30, seed = 2026)   # format commun
```

**6. Sortie obtenue**

```
Warning: Fewer than 100 bootstrap samples: confidence intervals may be unreliable
    Component         Parameter Estimate     SE p-value 95%Lower 95%Upper
 Longitudinal       (Intercept)   5.0579 0.1076  0.0000   4.8468   5.2848
                           time  -0.0072 0.0045  0.1069  -0.0129   0.0029
              hsStentless valve   0.0663 0.0418  0.1132  -0.0146   0.1283
                            age  -0.0003 0.0017  0.8659  -0.0041   0.0030
                            sex  -0.1743 0.0474  0.0002  -0.2716  -0.0932
      Failure hsStentless valve   0.1796 0.3459  0.6035  -0.2698   0.9089
                            age   0.1037 0.0203  0.0000   0.0598   0.1347
                            sex  -0.0178 0.2612  0.9455  -0.4650   0.4887
  Association           gamma_0   1.3108 0.5053  0.0095   0.4093   2.0980
     Variance               U_0   0.1054 0.0133      NA   0.0758   0.1237
                            U_1   0.0017 0.0003      NA   0.0012   0.0021
                       Residual   0.0371 0.0036      NA   0.0315   0.0442
```

**Temps de calcul** (`system.time`) : 30 réplications en **10,5 s**, soit 0,35 s par réplication (un premier essai sur la même machine chargée a pris 20,5 s). Estimation : environ **35 s** pour `n.boot = 100` et **2,9 min** pour `n.boot = 500`.

**7. Interprétation**

- **γ = 1,311**, SE 0,505, IC [0,409 ; 2,098], p = 0,0095. L'IC exclut 0 : le lien entre le LVMI latent et le risque de décès est significatif.
- La SE de γ est grande (39 % de l'estimation) : seuls 54 décès informent l'association.
- Les autres effets significatifs sont `sex` (longitudinal) et `age` (survie). `time` et `hs` ne le sont pas.
- Les variances ont des IC qui excluent 0 (U₁ : [0,0012 ; 0,0021]) : la pente aléatoire est nécessaire.
- **Limite d'un petit n.boot** : avec 30 réplications, la borne à 2,5 % est presque la valeur minimale observée. Une seule réplication extrême la déplace. Les SE (écart-type) sont plus stables que les bornes. Pour le rapport final, viser `n.boot = 100` à 200 (35 à 70 s).

**8. Pièges**

- L'avertissement `n.boot < 100` est normal.
- `jointSE()` ne vérifie pas la convergence de chaque réplication.
- Le temps est proportionnel à `n.boot` et à la complexité du modèle (`quad` ≈ 4 fois plus lent).
- `Component` est vide sauf en tête de bloc : ne pas filtrer sur cette colonne sans la compléter d'abord (c'est l'origine du bug de `tidy`).
- Pas de p-valeur pour les variances : un test de Wald n'est pas adapté à un paramètre positif.

**9. Format commun Shiny.** `e3_jointSE(fit, n.boot, seed)` → `tableau` = sortie de `jointSE`, `temps` = secondes, `interpretation` (avec l'extrapolation du temps). À lancer depuis un bouton (`observeEvent`), voir README.

### 4.2 `to.unbalanced`

**1. À quoi elle sert.** Passer du format **équilibré / large** (une ligne par patient, une colonne par temps de mesure) au format **déséquilibré / long** (une ligne par mesure). C'est le format qu'attendent `jointdata()`, `lme()` et `variogram()`.

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `data` | données au format large | `mental` |
| `id.col` | colonne identifiant | 1 (`id`) |
| `times` | temps correspondant aux colonnes Y | `c(0, 1, 2, 4, 6, 8)` (semaines) |
| `Y.col` | colonnes des mesures | 2:7 (`Y.t0` … `Y.t8`) |
| `other.col` | variables par patient, recopiées sur chaque ligne | 8:11 (`treat`, `n.obs`, `surv.time`, `cens.ind`) |

**3. Ce qu'elle renvoie.** Un `data.frame` long : `id`, `time`, la mesure (colonne nommée d'après la première colonne Y, `Y.t0`, que l'on renomme `Y`), puis les autres variables.

**4. Prérequis.** Aucun (`mental` est fourni par joineR).

**5. Exemple**

```r
mental.unbalanced <- to.unbalanced(mental, id.col = 1, times = c(0, 1, 2, 4, 6, 8),
                                   Y.col = 2:7, other.col = 8:11)
names(mental.unbalanced)[3] <- "Y"
e3_to.unbalanced(mental)
```

**6. Sortie obtenue**

```
         format lignes colonnes mesures_NA
 large (entrée)    150       11        215
  long (sortie)    900        7        215

  id time  Y treat n.obs surv.time cens.ind
1  1    0 55     2     1     0.704        0
2  1    1 NA     2     1     0.704        0
3  1    2 NA     2     1     0.704        0
...
7  2    0 44     1     1     0.740        0
```

**7. Interprétation.** 150 patients × 6 temps = 900 lignes. Les 215 mesures manquantes du format large restent présentes comme lignes avec `Y = NA` : `to.unbalanced` garde une ligne par patient et par temps **prévu**. Le patient 1 n'a été mesuré qu'à la semaine 0 (`n.obs = 1`) : il est sorti de l'étude à 0,704 semaine.

**8. Pièges**

- Renommer la colonne de mesure (elle s'appelle `Y.t0`).
- Retirer les lignes `NA` avant certaines analyses (`long[!is.na(long$Y), ]`).
- `times` doit avoir la même longueur que `Y.col` et le même ordre.

**9. Format commun Shiny.** `e3_to.unbalanced(data, id.col, times, Y.col, other.col)` → `objet` = données longues, `tableau` = dimensions et NA.

### 4.3 `to.balanced`

**1. À quoi elle sert.** L'inverse : passer du format long au format large (une colonne par temps observé). C'est utile pour `summarybal()`, pour calculer des corrélations entre temps ou pour un tableau descriptif.

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `data` | données longues | `mental.unbalanced` |
| `id.col`, `time.col` | colonnes identifiant et temps | 1, 2 |
| `Y.col` | mesure(s) | 3 |
| `other.col` | variables par patient | 4:7 |

**3. Ce qu'elle renvoie.** Un `data.frame` large : une ligne par patient, une colonne `Y.<temps>` par temps distinct.

**4. Prérequis.** Données longues : on fait l'aller-retour `mental` → `to.unbalanced` → `to.balanced`.

**5. Exemple**

```r
mental.balanced <- to.balanced(mental.unbalanced, id.col = 1, time.col = 2,
                               Y.col = 3, other.col = 4:7)
# Contre-exemple : temps irréguliers
hv.large <- to.balanced(heart.valve[, c("num", "time", "log.lvmi")],
                        id.col = 1, time.col = 2, Y.col = 3)
e3_to.balanced(mental)
```

**6. Sortie obtenue**

```
                                   jeu lignes colonnes NA_mesures
                mental large (origine)    150       11        215
                           mental long    900        7        215
                 mental large (retour)    150       11        215
 heart.valve large (temps irréguliers)    256      785     199716
Noms des colonnes au retour : id, Y.t0, Y.t1, Y.t2, Y.t4, Y.t6, Y.t8, treat, n.obs, surv.time, cens.ind.
```

**7. Interprétation**

- **Aller-retour sans perte** : les 900 valeurs (dont 215 NA) sont identiques à l'origine (`all.equal` vrai).
- **Contre-exemple heart.valve** : 256 patients mais **785 colonnes**, dont 99,5 % de NA. Les temps de mesure sont continus et propres à chaque patient : chaque temps distinct devient une colonne. Le format large n'a de sens que pour un **plan équilibré** (mêmes temps pour tous).

**8. Pièges**

- Les temps doivent être exactement égaux d'un patient à l'autre (0,99 et 1,00 font deux colonnes). Arrondir ou regrouper les temps avant si nécessaire.
- Les noms de colonnes sont construits avec le nom de la mesure.

**9. Format commun Shiny.** `e3_to.balanced(data_large, times, Y.col, other.col, contre_exemple)` → `objet` = données larges, `tableau` = dimensions.

### 4.4 `summarybal`

**1. À quoi elle sert.** Décrire des données équilibrées : moyenne et variance de la réponse à chaque temps, et matrice de corrélation entre temps. C'est la première description à faire avant de choisir une structure de covariance.

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `object` | données larges | `mental` |
| `Y.col` | colonnes des mesures | 2:7 |
| `times` | temps correspondants | `c(0, 1, 2, 4, 6, 8)` |
| `use` | gestion des NA pour les corrélations | `"pairwise.complete.obs"` (le défaut `"all.obs"` donne ici le même résultat) |
| `na.rm` | ignorer les NA dans moyennes et variances | TRUE |

**3. Ce qu'elle renvoie.** Une liste : `mean.vect` (temps, moyenne), `variance` (une par temps), `cor.mtx` (6 × 6).

**4. Prérequis.** Données au format large (`mental`).

**5. Exemple**

```r
summarybal(mental, Y.col = 2:7, times = c(0, 1, 2, 4, 6, 8), na.rm = TRUE)
e3_summarybal(mental, groupe = "treat")   # + n observés et moyennes par groupe
```

**6. Sortie obtenue**

```
 temps n_observes pct_manquant moyenne variance moy_treat=1 n_treat=1 moy_treat=2 n_treat=2 moy_treat=3 n_treat=3
     0        150          0.0   55.77   132.12       55.44        50       56.60        50       55.28        50
     1        148          1.3   53.03   152.74       56.96        49       53.18        49       49.04        50
     2        127         15.3   50.37   167.54       53.61        38       51.18        44       46.84        45
     4        108         28.0   48.63   168.67       52.40        30       50.75        40       43.42        38
     6         84         44.0   46.94   228.88       55.43        23       45.93        28       41.88        33
     8         68         54.7   46.03   181.49       52.56        16       44.64        25       43.44        27

Matrice de corrélation entre temps :
     [,1] [,2] [,3] [,4] [,5] [,6]
[1,] 1.00 0.59 0.45 0.42 0.34 0.30
[2,] 0.59 1.00 0.78 0.68 0.66 0.61
[3,] 0.45 0.78 1.00 0.80 0.71 0.62
[4,] 0.42 0.68 0.80 1.00 0.81 0.74
[5,] 0.34 0.66 0.71 0.81 1.00 0.87
[6,] 0.30 0.61 0.62 0.74 0.87 1.00
```

**7. Interprétation**

- **Moyennes** : le score passe de 55,8 à 46,0 en 8 semaines (un score plus bas signifie un état moins grave). La baisse est nette dans le groupe 3 (55,3 → 43,4), plus faible dans le groupe 2 (56,6 → 44,6) et absente dans le groupe 1 (55,4 → 52,6).
- **Sorties d'étude** : 150 patients mesurés à la semaine 0, mais **68 seulement à la semaine 8 (55 % de manquants)**. Les sorties sont plus nombreuses dans le groupe 1 (16 restants sur 50).
- **Variance** : elle augmente de 132 à 229 (semaine 6). Les patients se dispersent au cours du temps, ce qui va dans le sens d'une pente aléatoire.
- **Corrélations** : 0,59 entre les semaines 0 et 1, mais 0,30 entre les semaines 0 et 8. Elle diminue quand l'écart de temps augmente (corrélation sérielle), sans tomber à 0 (effet patient stable).
- **Point clé** : 63 patients sur 150 ont une sortie « potentiellement informative » (`cens.ind = 1`). Si ce sont les plus graves qui sortent, la moyenne des présents baisse artificiellement : comparer ces moyennes brutes entre groupes peut être biaisé. C'est la motivation même du modèle conjoint.

**8. Pièges.** Ne s'applique qu'à des données **équilibrées**. Le nombre de mesures par temps n'est pas donné par `summarybal` (nous l'ajoutons). La documentation de `mental` est fausse sur la taille (150 et non 100) et sur le codage de `treat` (1, 2, 3).

**9. Format commun Shiny.** `e3_summarybal(data, Y.col, times, groupe, use)` → `tableau` par temps ; `objet$summarybal$cor.mtx` pour une carte de chaleur.

### 4.5 `subset.jointdata`

**1. À quoi elle sert.** Garder certains patients dans un objet `jointdata`, **dans les trois blocs à la fois** (longitudinal, survie, base). L'objet reste cohérent, ce que ne garantit pas un filtre fait à la main sur un seul `data.frame`.

**2. Arguments.** `x` : objet `jointdata` (`heart.valve.jd`). `subj.subset` : vecteur d'identifiants **uniques** (patients décédés ou censurés).

**3. Ce qu'elle renvoie.** Un objet `jointdata` restreint.

**4. Prérequis.** `heart.valve.jd` (équipe 2).

**5. Exemple**

```r
ids_dcd  <- heart.valve.jd$survival$num[heart.valve.jd$survival$status == 1]
ids_cens <- heart.valve.jd$survival$num[heart.valve.jd$survival$status == 0]
jd_dcd  <- subset(heart.valve.jd, ids_dcd)
jd_cens <- subset(heart.valve.jd, ids_cens)
e3_subset.jointdata(heart.valve.jd)
```

**6. Sortie obtenue**

```
                 groupe sujets mesures mesures_par_sujet moyenne_Y moyenne_derniere_mesure
 événement (status = 1)     54     161              2.98     5.108                   5.106
   censuré (status = 0)    202     827              4.09     4.982                   4.968
                   tous    256     988              3.86     5.002                   4.997
```

**7. Interprétation**

- Les patients décédés ont un log(LVMI) moyen plus élevé (5,108 contre 4,982, soit un LVMI supérieur d'environ 13 %), y compris à leur dernière mesure (5,106 contre 4,968). Cela va dans le sens de γ > 0.
- Ils ont aussi moins de mesures (2,98 contre 4,09 par patient) : ils **sortent plus tôt**. C'est exactement la sortie informative que le modèle conjoint prend en compte.

**8. Pièges.** `subj.subset` sans doublons. Les identifiants doivent exister. Ne pas comparer des AIC entre sous-ensembles.

**9. Format commun Shiny.** `e3_subset.jointdata(data, statut_col, Y.col)` → `objet$evenement`, `objet$censure`, `tableau` comparatif.

### 4.6 `sample.jointdata`

**1. À quoi elle sert.** Tirer au hasard `size` patients (avec toutes leurs données). Deux usages : rendre un graphique lisible (5 à 20 trajectoires au lieu de 256) et tester rapidement un code lent (par exemple un `jointSE`) sur un sous-échantillon.

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `x` | objet `jointdata` | `heart.valve.jd` |
| `size` | nombre de patients | 20, puis 100 |
| `replace` | tirage avec remise | FALSE (défaut **réel**) |

**3. Ce qu'elle renvoie.** Un objet `jointdata`. Avec `replace = TRUE`, les patients sont renumérotés 1..size (c'est ce que fait `jointSE`).

**4. Prérequis.** `heart.valve.jd`. Fixer la graine.

**5. Exemple**

```r
set.seed(94561)
heart.jd.sample <- sample.jointdata(heart.valve.jd, size = 20)
e3_sample.jointdata(heart.valve.jd, size = 20)
e3_sample.jointdata(heart.valve.jd, size = 100, seed = 1)   # + temps de joint()
```

**6. Sortie obtenue**

```
                                      jeu sujets mesures evenements        ids_exemple
                                  complet    256     988         54      1, 2, 3, 4, 5
 échantillon (size = 20, replace = FALSE)     20      63          1 15, 20, 37, 45, 55

                                       jeu sujets mesures evenements       ids_exemple temps_joint_s gamma
                                   complet    256     988         54     1, 2, 3, 4, 5          0.36 1.311
 échantillon (size = 100, replace = FALSE)    100     368         19 7, 13, 14, 20, 21          0.15 1.066
```

**7. Interprétation**

- 20 patients donnent un graphique lisible, mais **un seul décès** : impossible d'ajuster un modèle conjoint sur cet échantillon.
- Avec 100 patients (19 décès), `joint()` passe de 0,36 s à 0,15 s, et γ change (1,066 contre 1,311). Un sous-échantillon sert à **tester un code**, pas à conclure.

**8. Pièges.** L'aide dit `replace = TRUE` par défaut, mais c'est **FALSE** en réalité. Avec `replace = TRUE`, un même patient peut apparaître plusieurs fois sous des numéros différents. Toujours fixer la graine.

**9. Format commun Shiny.** `e3_sample.jointdata(data, size, replace, seed, temps_joint)` → `objet` = échantillon (à passer à `plot()`), `tableau` comparatif.

### 4.7 `summary.jointdata`

**1. À quoi elle sert.** Vérifier rapidement le contenu d'un objet `jointdata` avant de modéliser : nombre de patients, variables et leurs classes, nombre de décès et de censures, temps de mesure.

**2. Arguments.** `object` : objet `jointdata`.

**3. Ce qu'elle renvoie.** Une liste de 5 éléments : `subjects`, `longitudinal` (nom et classe), `survival` (nombre de décès et de censures), `baseline` (nom et classe), `times` (les temps si l'étude est équilibrée avec au plus 20 temps, sinon un message).

**4. Prérequis.** `heart.valve.jd` ; `mental.jd` (construit dans `run_equipe3.R`) pour le cas équilibré.

**5. Exemple**

```r
summary(heart.valve.jd)
e3_summary.jointdata(heart.valve.jd)
e3_summary.jointdata(mental.jd)
```

**6. Sortie obtenue**

```
heart.valve.jd :
 sujets 256 | longitudinal : time (numeric), log.lvmi (numeric)
 Number of subjects that fail: 54 | censored: 202
 baseline : age (numeric), hs (factor), sex (integer)
 times : "Unbalanced longitudinal study or more than twenty observation times"

mental.jd :
 sujets 150 | longitudinal : time (numeric), Y (integer) | 63 événements, 87 censures
 baseline : treat (integer) | temps : 0, 1, 2, 4, 6, 8
```

**7. Interprétation.** heart.valve : 21,1 % de décès (54/256), étude non équilibrée (temps propres à chaque patient). `hs` est un facteur, donc `joint()` estimera un coefficient pour `Stentless valve` contre `Homograft`. Pour mental, les 6 temps du plan apparaissent bien, et 63 patients ont une sortie potentiellement informative.

**8. Pièges.** `treat` est de classe `integer` dans `mental` : il serait traité comme une variable **numérique** (1, 2, 3) dans un modèle. Il faut le passer en `factor()` pour comparer des groupes. Le statut ne doit pas être repéré par sa position (voir 1.3, point 8).

**9. Format commun Shiny.** `e3_summary.jointdata(data)` → `tableau` (élément / contenu).

---

## 5. Personne 3 : graphiques et comparaison des modèles

Les 4 fonctions graphiques dessinent en base R et renvoient `invisible(NULL)`. Figures dans `sorties/figures/`.

### 5.1 `plot.jointdata`

**1. À quoi elle sert.** Tracer les **trajectoires individuelles** (« spaghetti plot ») d'un marqueur : une ligne par patient. C'est le premier graphique de toute analyse longitudinale : il montre le niveau, la tendance, la dispersion entre patients et l'irrégularité des visites.

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `x` | objet `jointdata` | `heart.valve.jd` |
| `Y.col` | variable à tracer | `"log.lvmi"` |
| `type` | `"l"` lignes (défaut), `"p"` points, `"b"` les deux | `"l"` |
| `xlab`, `main`, `xlim`, `ylim` | habillage | titre en français |
| `...` | options graphiques (`col`, `lwd`…) | `col = "grey60"` |

**3. Ce qu'elle renvoie.** Rien (un graphique).

**4. Prérequis.** `heart.valve.jd`.

**5. Exemple**

```r
plot(heart.valve.jd, Y.col = "log.lvmi", col = "grey60",
     main = "Trajectoires individuelles de log(LVMI)", xlab = "Temps depuis la chirurgie (années)")
e3_plot.jointdata(heart.valve.jd)   # + tendance moyenne lowess en rouge
```

**6. Sortie obtenue.** `sorties/figures/p3_plot_jointdata.png`.

**7. Interprétation.** Les log(LVMI) vont de 3,56 à 6,35, avec une forte dispersion entre patients pour un écart de suivi faible, ce qui confirme un effet patient (74 % de la variance). La tendance moyenne (lowess) baisse légèrement d'environ 5,08 à 4,93 vers 1,5–2 ans (régression de la masse ventriculaire après la chirurgie), puis remonte lentement vers 5,05. Le modèle linéaire en temps de `joint()` ne capte que la tendance globale (−0,007 par an). Quelques segments presque verticaux près de t = 0 correspondent à deux mesures très proches dans le temps mais très différentes : c'est l'erreur de mesure.

**8. Pièges.** L'axe des y s'appelle toujours « value » : `ylab` provoque une erreur. Avec `Y.col` absent, toutes les variables longitudinales sont tracées et `par(mfrow)` est modifié. Avec 256 patients, utiliser une couleur claire.

**9. Format commun Shiny.** `e3_plot.jointdata(data, Y.col, col, lissage, main, xlab)` dans `renderPlot()`.

### 5.2 `lines.jointdata`

**1. À quoi elle sert.** **Ajouter** des trajectoires à un graphique déjà ouvert par `plot()`. On superpose ainsi des groupes dans des couleurs différentes.

**2. Arguments.** `x` : objet `jointdata` (souvent un sous-ensemble) ; `Y.col` : **une seule** variable ; `...` : `col`, `lwd`, `lty`.

**3. Ce qu'elle renvoie.** Rien (ajoute des lignes).

**4. Prérequis.** Un graphique ouvert (`plot.jointdata`) ; `subset.jointdata` ou `sample.jointdata` pour choisir les patients.

**5. Exemple**

```r
plot(subset(heart.valve.jd, ids_cens), Y.col = "log.lvmi", col = "grey75")
lines(subset(heart.valve.jd, ids_dcd), Y.col = "log.lvmi", col = "red")
e3_lines.jointdata(heart.valve.jd, mode = "statut")
e3_lines.jointdata(heart.valve.jd, mode = "echantillon", size = 5, seed = 1)
```

**6. Sortie obtenue.** `sorties/figures/p3_lines_statut.png` (décédés en rouge, censurés en gris) ; `sorties/figures/p3_lines_echantillon.png` (5 patients ayant au moins 3 mesures : 17, 56, 67, 90, 205).

**7. Interprétation**

- Les trajectoires des 54 décédés (rouge) sont plus **courtes** (sortie précoce) et plutôt dans la **moitié haute** du nuage, comme le confirment les moyennes (5,11 contre 4,98).
- Sur l'échantillon, chaque patient a son niveau propre et sa propre évolution : le patient 90 passe de 4,9 à environ 5,5, le patient 205 baisse de 5,4 à 4,7. Cela illustre la pente aléatoire.

**8. Pièges.** `lines()` sans graphique ouvert provoque une erreur. Plusieurs `Y.col` donnent l'erreur « Only one longitudinal response is possible to plot ». Un patient à une seule mesure n'a pas de ligne : nous tirons parmi les patients à 3 mesures ou plus. Fixer `xlim`/`ylim` sur le premier `plot()` pour que les lignes ajoutées ne sortent pas du cadre.

**9. Format commun Shiny.** `e3_lines.jointdata(data, Y.col, mode = c("statut", "echantillon"), size, seed, min_mesures)` dans `renderPlot()`.

### 5.3 `points.jointdata`

**1. À quoi elle sert.** **Ajouter** les mesures elles-mêmes (un point par visite) à un graphique ouvert. On voit alors quand et combien de fois chaque patient a été mesuré.

**2. Arguments.** `x`, `Y.col` (une seule variable), `...` (`col`, `pch`, `cex`).

**3. Ce qu'elle renvoie.** Rien (ajoute des points).

**4. Prérequis.** Un graphique ouvert ; `sample.jointdata` et `subset.jointdata`.

**5. Exemple**

```r
plot(heart.valve.jd, Y.col = "log.lvmi", col = "grey85")
set.seed(7); ech <- sample.jointdata(heart.valve.jd, size = 4)
for (k in ech$subject) {
  lines(subset(ech, k), Y.col = "log.lvmi", lty = 2)
  points(subset(ech, k), Y.col = "log.lvmi", pch = 19)
}
e3_points.jointdata(heart.valve.jd, size = 4, seed = 7)
```

**6. Sortie obtenue.** `sorties/figures/p3_points_jointdata.png` : patient 42 (3 mesures), 159 (5 mesures), 211 (1 mesure), 220 (1 mesure).

**7. Interprétation.** Les visites ont lieu à des temps **irréguliers** (par exemple 2,8 ; 4,0 ; 4,8 ans pour le patient 42) et en nombre très variable (1 à 5 ici, 1 à 10 dans l'étude ; 51 patients n'ont qu'une mesure). Deux conséquences : il faut le format long et un modèle à temps continu (pas d'ANOVA à temps fixes) ; et pour 51 patients, la trajectoire individuelle n'est pas identifiable seule : les effets aléatoires empruntent l'information aux autres patients.

**8. Pièges.** Mêmes contraintes que `lines()`. `points()` seul donne un nuage sans lien entre les mesures d'un même patient : le combiner avec `lines()`.

**9. Format commun Shiny.** `e3_points.jointdata(data, Y.col, size, seed)` dans `renderPlot()`.

### 5.4 `plot.vargm` (et `e3_resume_vargm` pour les chiffres)

**1. À quoi elle sert.** Tracer le **variogramme empirique**, l'outil de Diggle pour décrire la structure de corrélation d'un marqueur répété. Pour chaque paire de mesures d'un **même** patient, on calcule l'écart de temps u = |t_j − t_k| et le demi-carré de la différence v = ½(r_j − r_k)². La moyenne de v en fonction de u s'appelle le variogramme. La ligne horizontale sigma2 est la variance totale, estimée sur des paires de patients **différents**.

**Comment le lire** :

- **effet pépite** (*nugget*) : la valeur quand u → 0, soit la variance de l'**erreur de mesure** (deux mesures très proches ne diffèrent que par l'erreur) ;
- **palier** (*sill*) : sigma2, la variance totale ;
- **palier − pépite** : la variance des différences stables entre patients (intercept aléatoire) ;
- **pente** : si le variogramme monte avec u, la corrélation baisse avec l'écart de temps (pente aléatoire ou corrélation sérielle).

**2. Arguments**

| Argument | Rôle | Valeur |
|---|---|---|
| `x` | objet `vargm` | `heart.vgm` |
| `points` | afficher le nuage des (u, v) | FALSE (lisible), TRUE (complet) |
| `smooth` | lissage par spline au lieu de moyennes par classe | FALSE |
| `bdw` | largeur des classes de u | NULL = (max − min)/10 |
| `follow.time` | intervalle de u à tracer | NULL |

**3. Ce qu'elle renvoie.** Rien (un graphique).

**4. Prérequis.** `heart.vgm` (équipe 2) : `variogram()` sur les résidus de `lm(log.lvmi ~ time + hs + age + sex)`.

**5. Exemple**

```r
d <- merge(heart.valve.jd$longitudinal, heart.valve.jd$baseline, by = "num")
heart.vgm <- variogram(indv = d$num, time = d$time,
                       Y = resid(lm(log.lvmi ~ time + hs + age + sex, data = d)))
plot(heart.vgm, points = FALSE, ylim = c(0, 0.17))
e3_plot.vargm(heart.vgm, points = FALSE); e3_resume_vargm(heart.vgm)
```

**6. Sortie obtenue.** `sorties/figures/p3_plot_vargm.png` et `p3_plot_vargm_points.png`.

```
2189 paires intra-sujet ; sigma2 = 0.1354
 classe_u paires v_moyen part_de_sigma2_pct
  [0,0.5]     71  0.0522               38.6
  (0.5,1]    295  0.0266               19.7
    (1,2]    524  0.0414               30.6
    (2,3]    439  0.0390               28.8
    (3,4]    319  0.0493               36.4
    (4,6]    397  0.0543               40.1
    (6,8]    130  0.0872               64.4
  (8,Inf]     14  0.1478              109.2
```

**7. Interprétation**

- **Pépite** ≈ 0,032 (moyenne pour u ≤ 1 an), soit 23 % de sigma2. C'est l'ordre de grandeur de la variance résiduelle estimée par `joint()` (0,037) : la part d'erreur de mesure est cohérente.
- **Palier − pépite** ≈ 0,104 (77 %). C'est presque exactement Var(U₀) estimée par `joint()` (0,105) : forte variance stable entre patients, donc intercept aléatoire indispensable.
- **Le variogramme monte** : environ 0,04 jusqu'à 4 ans, 0,054 entre 4 et 6 ans, 0,087 entre 6 et 8 ans. Deux mesures éloignées d'un même patient se ressemblent moins que deux mesures proches. Cela plaide pour **`model = "intslope"` plutôt que `"int"`**, en accord avec l'AIC (813 contre 858). La dernière classe (14 paires seulement) est instable.

**8. Pièges**

- `variogram()` prend 15 à 20 s ici (coût quadratique) : le calculer une fois (objet commun), pas à chaque clic dans Shiny.
- Calculer le variogramme sur des **résidus**, pas sur des données brutes avec une tendance.
- `points = TRUE` donne 2 189 points dont beaucoup hors cadre : fixer `ylim`.
- Les classes sont de largeur égale : les dernières contiennent peu de paires.

**9. Format commun Shiny.** `e3_plot.vargm(vgm, points, smooth, follow.time, ylim)` dans `renderPlot()` ; `e3_resume_vargm(vgm)$tableau` dans `renderTable()`.

### 5.5 Comparaison : modèle conjoint, modèle mixte seul, Cox seul

**Modèles ajustés avec les mêmes covariables**

```r
d_long <- merge(heart.valve.jd$longitudinal, heart.valve.jd$baseline, by = "num")
d_surv <- merge(heart.valve.jd$survival, heart.valve.jd$baseline, by = "num")
m_lme <- lme(log.lvmi ~ time + hs + age + sex, random = ~ time | num,
             data = d_long, method = "ML")          # (a) mêmes effets fixes et aléatoires
m_cox <- coxph(Surv(fuyrs, status) ~ hs + age + sex, data = d_surv)   # (b)
# (c) fit.joint, SE bootstrap = fit.joint.se
res <- e3_comparaison(heart.valve.jd, fit.joint, se = fit.joint.se, bonus = TRUE)
```

**Tableau côte à côte** (SE du modèle conjoint = bootstrap, 30 réplications ; IC du modèle conjoint = percentiles bootstrap ; IC des modèles séparés = estimation ± 1,96 SE)

| Composante | Paramètre | Séparé : est. (SE) | IC séparé | Conjoint : est. (SE boot) | IC boot | Écart |
|---|---|---|---|---|---|---|
| Longitudinal (lme) | (Intercept) | 5,0674 (0,1170) | [4,838 ; 5,297] | 5,0579 (0,1076) | [4,847 ; 5,285] | −0,2 % |
| | time | −0,0089 (0,0049) | [−0,0185 ; 0,0008] | −0,0072 (0,0045) | [−0,0129 ; 0,0029] | +19 % |
| | hsStentless valve | 0,0673 (0,0455) | [−0,022 ; 0,156] | 0,0663 (0,0418) | [−0,015 ; 0,128] | −1,5 % |
| | age | −0,0004 (0,0019) | [−0,004 ; 0,003] | −0,0003 (0,0017) | [−0,004 ; 0,003] | – |
| | sex | −0,1754 (0,0458) | [−0,265 ; −0,086] | −0,1743 (0,0474) | [−0,272 ; −0,093] | +0,7 % |
| Survie (Cox) | hsStentless valve | 0,1101 (0,3107) | [−0,499 ; 0,719] | 0,1796 (0,3459) | [−0,270 ; 0,909] | +63 % |
| | age | 0,1005 (0,0178) | [0,066 ; 0,136] | 0,1037 (0,0203) | [0,060 ; 0,135] | +3,2 % |
| | sex | −0,0105 (0,2983) | [−0,595 ; 0,574] | −0,0178 (0,2612) | [−0,465 ; 0,489] | – |
| Association | γ | (supposé 0) | – | 1,3108 (0,5053) | [0,409 ; 2,098] | – |
| **Bonus** : Cox, marqueur dépendant du temps | log.lvmi (dernière valeur) | 1,1642 (0,4003), p = 0,0036 | [0,380 ; 1,949] | γ = 1,3108 | [0,409 ; 2,098] | +12,6 % |

**Interprétation**

1. **Sous-modèle longitudinal.** La pente de temps vaut −0,0089 par an avec le modèle mixte seul, contre −0,0072 avec le modèle conjoint, soit 19 % plus forte en valeur absolue dans l'analyse séparée. C'est le sens attendu d'une **sortie informative**. Les patients au LVMI élevé meurent plus tôt (γ > 0, subset en 4.5), si bien qu'en fin de suivi on ne mesure plus que des survivants au LVMI plus bas. L'analyse séparée lit cela comme une baisse plus rapide. Le modèle conjoint, qui relie la sortie au niveau latent, corrige ce biais. **Mais** ici l'écart (0,0017) est inférieur à une SE (0,0045) : les conclusions ne changent pas, et les autres effets fixes sont presque identiques. Avec 21 % de décès, le biais reste modeste ; il serait plus fort avec une sortie plus fréquente (comme dans `mental`, 55 % de manquants).
2. **Sous-modèle de survie.** Les effets sont du même ordre. Le facteur `age` est stable (HR 1,106 contre 1,109). L'effet de `hs` change le plus (HR 1,12 contre 1,20), mais il reste très imprécis et non significatif dans les deux cas. Le modèle conjoint ajoute surtout **γ**, l'information que les modèles séparés ignorent (ils supposent γ = 0) : la trajectoire du LVMI prédit le décès, au-delà de l'âge.
3. **Bonus : Cox avec le marqueur dépendant du temps.** On utilise la dernière valeur mesurée de log(LVMI), construite avec `survival::tmerge`. Coefficient 1,164 (HR 3,20 par unité, soit 1,12 pour +0,1), contre γ = 1,311 (1,14 pour +0,1). Ce ne sont pas exactement les mêmes paramètres : γ porte sur l'écart latent du patient à la moyenne de son groupe, le Cox sur la valeur mesurée. Mais ils mesurent tous deux le lien entre marqueur et risque. Le coefficient du Cox est **plus petit** (−11 %), comme le prévoit la théorie, pour deux raisons. (a) **Erreur de mesure** : la valeur observée contient l'erreur ε (écart-type 0,19), ce qui « dilue » le coefficient vers 0 (biais d'atténuation). (b) **Valeur figée entre deux visites** : on garde une mesure parfois vieille de plusieurs années, alors que la vraie valeur évolue. Le modèle conjoint utilise la trajectoire latente, sans erreur et définie à chaque instant. Les 254 intervalles avant la première mesure de chaque patient sont exclus du Cox (0 décès concerné).
4. **Log-vraisemblances : ce qui est comparable et ce qui ne l'est pas.**

| Modèle | logLik | Comparable avec… |
|---|---|---|
| conjoint, totale | −394,71 | autres modèles conjoints sur les mêmes données (AIC, test du rapport de vraisemblance si modèles emboîtés, ex. sepassoc : LR = 4,60, p = 0,032) |
| conjoint, part longitudinale (`jointy`) | −104,52 | lme seul en ML : −104,45. Presque identiques : intégrer la survie ne dégrade pas l'ajustement du marqueur. |
| conjoint, part survie (`jointn`) | −290,19 | **pas** avec coxph : la vraisemblance de joineR inclut le risque de base |
| Cox seul (vraisemblance **partielle**) | −240,43 | seulement avec d'autres coxph sur les mêmes données |

Additionner lme (ML) et Cox (partielle) pour les opposer au modèle conjoint n'aurait pas de sens : les échelles diffèrent. Un lme ajusté en REML (le défaut de `lme`) ne serait pas non plus comparable à un modèle en ML. Pour tester l'association, on s'appuie donc sur l'**IC bootstrap de γ**, qui exclut 0.

**Conclusion clinique cohérente** : les trois approches concluent que l'âge augmente fortement le risque de décès, que les femmes ont un LVMI plus bas et que le type de valve n'a pas d'effet démontré. Seul le modèle conjoint montre et quantifie, sans biais d'atténuation, que **la persistance d'une masse ventriculaire élevée après la chirurgie est associée à la mortalité**.

---

## 6. Scripts au format commun

Tous les fichiers sont dans `equipe3/`. Chaque fichier `R/e3_*.R` contient **une seule fonction** avec des arguments par défaut, une graine en argument quand il y a de l'aléatoire, et un exemple d'appel en commentaire. Aucun `setwd()`, `rm(list = ls())`, `install.packages()`, `View()`, `print()` de débogage ni chemin absolu. Aucune fonction n'écrit sur le disque.

| Fichier | Contenu | Personne |
|---|---|---|
| `00_setup.R` | chargement de joineR, survival, nlme ; vérification de la version ; `source()` de tous les `R/e3_*.R` | – |
| `00_objets_communs.R` | crée `heart.valve.jd`, `fit.joint`, `heart.vgm`, `fit.joint.se` s'ils n'existent pas ; vérifie le contrat | – |
| `R/e3_joint.R` | `e3_joint()` | P1 |
| `R/e3_structure_joint.R` | `e3_structure_joint()` | P1 |
| `R/e3_summary.joint.R` | `e3_summary.joint()` | P1 |
| `R/e3_tidy.joint.R` | `e3_tidy.joint()` (avec correction du bug) | P1 |
| `R/e3_glance.joint.R` | `e3_glance.joint()` | P1 |
| `R/e3_simjoint.R` | `e3_simjoint()` | P1 |
| `R/e3_jointSE.R` | `e3_jointSE()` | P2 |
| `R/e3_to.unbalanced.R` | `e3_to.unbalanced()` | P2 |
| `R/e3_to.balanced.R` | `e3_to.balanced()` | P2 |
| `R/e3_summarybal.R` | `e3_summarybal()` | P2 |
| `R/e3_subset.jointdata.R` | `e3_subset.jointdata()` | P2 |
| `R/e3_sample.jointdata.R` | `e3_sample.jointdata()` | P2 |
| `R/e3_summary.jointdata.R` | `e3_summary.jointdata()` | P2 |
| `R/e3_plot.jointdata.R` | `e3_plot.jointdata()` | P3 |
| `R/e3_lines.jointdata.R` | `e3_lines.jointdata()` | P3 |
| `R/e3_points.jointdata.R` | `e3_points.jointdata()` | P3 |
| `R/e3_plot.vargm.R` | `e3_plot.vargm()` | P3 |
| `R/e3_resume_vargm.R` | `e3_resume_vargm()` (chiffres du variogramme) | P3 |
| `R/e3_comparaison.R` | `e3_comparaison()` (lme, Cox, conjoint, bonus Cox dépendant du temps) | P3 |
| `run_equipe3.R` | exécute **toutes** les analyses sans modification (≈ 2 min), enregistre les figures PNG | – |
| `sorties/sortie_run_equipe3.txt` | sortie console complète de la dernière exécution | – |
| `sorties/figures/*.png` | 6 figures pour le rapport LaTeX | – |

Lancement :

```r
source("equipe3/run_equipe3.R", encoding = "UTF-8")    # depuis la racine du projet
```

## 7. README pour l'équipe 4

Voir `README_equipe4.md` : chargement, objets requis, format de retour, liste des fonctions et de leurs arguments, mini application Shiny (`renderPlot`, `renderTable`, `renderText`), pièges. L'exemple Shiny a été testé avec `shiny::testServer()` : graphique, tableau et texte se calculent sans erreur, avant et après le calcul du bootstrap.

## 8. Checklist finale

- [x] **16 fonctions couvertes**, chacune avec explication, exemple exécuté, sortie réelle et interprétation : joint, jointSE, summary.joint, tidy.joint, glance.joint, simjoint, to.balanced, to.unbalanced, summarybal, subset.jointdata, sample.jointdata, summary.jointdata, plot.jointdata, lines.jointdata, points.jointdata, plot.vargm.
- [x] Structure de l'objet `joint` décrite à partir des noms réels (`names(fit.joint)`).
- [x] Modèle mathématique écrit ; 3 structures (`int`, `intslope`, `quad`) et `sepassoc` ajustées et comparées.
- [x] **jointSE** : `n.boot = 30`, `set.seed(2026)`, temps mesuré (10,5 s), extrapolation à 100 et 500 réplications, limite d'un petit `n.boot` expliquée.
- [x] **simjoint** : paramètres connus, réajustement, tableau vrai / estimé / écart, biais sur 20 répétitions.
- [x] **Comparaison** conjoint / lme seul / Cox seul interprétée, avec le bonus Cox dépendant du temps et la discussion sur les log-vraisemblances.
- [x] Scripts conformes au format commun ; `run_equipe3.R` s'exécute de bout en bout sans erreur.
- [x] README équipe 4 avec mini Shiny testé.
- [x] Écarts avec la documentation signalés (bug de `tidy`, aide de `mental`, `sample.jointdata`, `joint.object`, `simjoint`).
- [ ] **À valider avec l'équipe 2** : noms `heart.valve.jd` et `heart.vgm`, colonnes du contrat, variogramme calculé sur les résidus.
- [ ] **À décider en groupe** : garder `intslope` comme référence (choix argumenté ici) ou présenter `quad` (meilleur AIC) ; passer `n.boot` à 100–200 pour le rapport final (≈ 35–70 s).

## Références

- Henderson R, Diggle P, Dobson A. Joint modelling of longitudinal measurements and event time data. *Biostatistics* 2000; 1(4): 465–480.
- Wulfsohn MS, Tsiatis AA. A joint model for survival and longitudinal data measured with error. *Biometrics* 1997; 53(1): 330–339.
- Williamson PR, Kolamunnage-Dona R, Philipson P, Marson AG. Joint modelling of longitudinal and competing risks data. *Statistics in Medicine* 2008; 27: 6426–6438.
- Lim E, Ali A, Theodorou P, et al. A longitudinal study of the profile and predictors of left ventricular mass regression after stentless aortic valve replacement. *Ann Thorac Surg* 2008; 85(6): 2026–2029.
- Efron B, Tibshirani R. *An Introduction to the Bootstrap*. Chapman & Hall/CRC.
- Diggle PJ, Heagerty P, Liang KY, Zeger SL. *Analysis of Longitudinal Data*, 2e éd. Oxford University Press, 2002 (variogramme).
- Philipson P, Sousa I, Diggle P, et al. *joineR: Joint Modelling of Repeated Measurements and Time-to-Event Data*, paquet R version 1.2.9, CRAN.
