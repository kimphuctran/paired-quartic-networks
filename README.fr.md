# Réseaux quartiques appariés

[English](README.md) · **Français** · [Nederlands](README.nl.md) · [Tiếng Việt](README.vi.md)

Code, données et certificats de l’étude *Directed sum-of-squares certificates and Newton comparisons for paired quartic networks*.

Kim Phuc Tran · [kim-phuc.tran@ensait.fr](mailto:kim-phuc.tran@ensait.fr)

1. Univ. Lille, ENSAIT, ULR 2461 – GEMTEX – Génie et Matériaux Textiles, F-59000 Lille, France
2. International Chair in Data Science and Explainable Artificial Intelligence, International Research Institute for Artificial Intelligence and Digital Transformation (IAD), Dong A University, Da Nang, Vietnam

## Tableau de bord des résultats

Après avoir téléchargé ou cloné le dépôt, ouvrez le [tableau de bord](docs/results-dashboard.html) dans votre navigateur. Il fonctionne hors ligne. Sélectionnez **Français** dans le menu en haut de la page.

![Tableau de bord des résultats](docs/images/interface.webp)

Aperçu de Fig2.pdf. Les rapports comparent les temps mesurés à ceux de la méthode de Newton par blocs dans l’expérience archivée. Ces gains ne sont pas garantis sur d’autres systèmes.

[Convexification (PDF)](Fig1.pdf) · [Temps de calcul de Newton (PDF)](Fig2.pdf)

## Reproduire les résultats

Utilisez une copie intacte et sa révision Git d’origine pour vérifier les archives antérieures. Le pilote vérifie les sommes SHA-256, puis travaille dans un répertoire temporaire. La première commande n’exige que Python. Les deux suivantes installent les dépendances numériques et exécutent la vérification complète avec les solveurs natifs. Prévoyez Linux récent, make et un compilateur C++17. N’activez pas l’optimisation de Python. L’environnement consigné utilisait Python 3.12.16 et GCC 14.2.

~~~sh
python -B verify_all.py --stdlib
python -m pip install -r requirements.txt
python -B verify_all.py
~~~

L’exécution complète recompile trois bibliothèques, vérifie 2 100 points terminaux sur 100 trajectoires selon trois protocoles et 225 points supplémentaires pour le couplage. Elle recalcule les statistiques à partir des durées archivées, contrôle les autres expériences et régénère les figures. Pour mesurer les durées locales, exécutez `make` puis `python -B compare.py` dans `warm/`, `cold/` et `hybrid/` sur une copie distincte. La régénération peut écraser les tableaux.

## Organisation du dépôt

[gain](gain) · [envelope_demo](envelope_demo) · [gram](gram) — Vérifications des coefficients, enveloppe sur 491 points et matrices de Gram entières.

[scale](scale) · [networks](networks) · [asymmetric](asymmetric) — Réseaux de 10, 24 et 50 sites, arêtes signées ou non et groupes de tailles différentes.

[warm](warm) · [cold](cold) · [hybrid](hybrid) — Comparaisons de six méthodes avec ou sans point initial commun et de neuf calendriers hybrides.

[bbtiny](bbtiny) · [pilot](pilot) · [verify_boundary.py](verify_boundary.py) · [figures.py](figures.py) — Partitions spatiales, commande de rang faible, contre-exemple rationnel et figures vectorielles.

Les coefficients flottants représentent les nombres binaires enregistrés, sauf indication locale. La paire d’arête 1/10 et le triangle signé utilisent des coefficients rationnels. Les données sont synthétiques.
