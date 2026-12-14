# Partie LaTeX de l'équipe 3 : mode d'emploi pour Overleaf

## Fichiers

| Fichier | Rôle |
|---|---|
| `equipe3_section.tex` | Le texte de l'équipe 3 (sections 1 à 7 du document Markdown), à inclure dans le rapport avec `\input`. |
| `preambule_equipe3.tex` | Les paquets et réglages dont ce texte a besoin, à inclure dans le préambule du rapport. |
| `references_equipe3.bib` | Les 7 références citées, à fusionner avec le `.bib` du rapport. |
| `figures/` | Les 6 figures PNG produites par `run_equipe3.R`. |
| `equipe3_autonome.tex` | Compile la partie de l'équipe 3 seule, pour la relire. Le rapport final ne l'utilise pas. |
| `equipe3_checklist.tex` | La checklist interne de l'équipe. Seul `equipe3_autonome.tex` l'inclut : elle ne va pas dans le rapport. |

## Relire la partie seule sur Overleaf

1. Nouveau projet → *Upload Project* → envoyer un zip du dossier `latex/`.
2. Menu → *Main document* : choisir `equipe3_autonome.tex`.
3. Compilateur : **pdfLaTeX** (le défaut). Cliquer sur *Recompile*.

## Intégrer la partie dans le rapport du groupe (équipe 1)

1. Copier le dossier `latex/` dans le projet Overleaf du rapport et le renommer `equipe3/`.
2. Dans le préambule de `main.tex`, après `inputenc`, `fontenc` et `babel`, et **avant** `hyperref` :

   ```latex
   \input{equipe3/preambule_equipe3}
   ```

3. À l'endroit voulu du rapport, c'est-à-dire dans les parties (d) « explication des fonctions » et (e) « exemples d'utilisation » :

   ```latex
   \input{equipe3/equipe3_section}
   ```

4. Copier les 7 entrées de `references_equipe3.bib` dans le `.bib` du rapport. Le texte utilise seulement `\cite{...}`, ce qui fonctionne avec BibTeX, natbib et biblatex.

Les figures sont trouvées dans `figures/` comme dans `equipe3/figures/` : `\graphicspath` est réglé pour les deux cas.

## À savoir

- **Niveau des titres.** La partie commence par un `\section`. Pour l'intégrer sous une section du rapport, remplacer dans `equipe3_section.tex` :
  - `\subsubsection` par `\paragraph`,
  - puis `\subsection` par `\subsubsection`,
  - puis `\section` par `\subsection`,

  dans cet ordre.
- **Renvois.** Les renvois internes (« voir 3.4 ») sont des `\ref` vers des étiquettes `e3-…`. Leurs numéros suivent donc automatiquement la place de la partie dans le rapport.
- **Sorties console.** Elles sont copiées de `sorties/sortie_run_equipe3.txt` sans modification, sauf une ligne trop longue (section 4.3) coupée en deux. Une sortie trop large est réduite à la largeur de la page.
- **Longueur.** La partie occupe environ 24 pages en 11 points (27 pages avec la page de titre, la table des matières, la checklist et la bibliographie). Pour raccourcir le rapport, on peut retirer les tableaux « Signature et arguments » de chaque fonction, puisque la section 1.2 donne déjà toutes les signatures.
