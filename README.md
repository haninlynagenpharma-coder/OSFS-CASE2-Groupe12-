# Groupe 12, CASE 2 : reproductibilité d’une analyse d’imagerie du cancer colorectal

Examen Open Science \& Free Software, Master 1 Sciences pharmacologiques, USTHB (2026–2027)

|Pseudonyme|Contribution|
|-|-|
|Membre 1|Analyse IHC (Fiji/ImageJ)|
|Membre 2|Analyse IF et viabilité (Fiji/ImageJ)|
|Membre 3|Traitement et vérifications des données en Python, validation des mesures, analyses et génération des figures|
|Membre 4|Audit critique comparatif, évaluation FAIR, mesures Fiji complémentaires, gestion des preuves, coordination du rapport et gestion Git|

## 1\. Introduction et objectif

Deux laboratoires, Northbridge et Westhaven ont analysé les mêmes images simulées de cancer colorectal (marqueur EpCAM) et rapportent des résultats contradictoires Westhaven est une réanalyse : aucune expérience n’a été répétée

L’objectif est de déterminer quelles affirmations sont soutenues par les données en auditant les deux rapports en les confrontant à des mesures indépendantes et en évaluant le dossier selon les principes FAIR

## 2\. Méthodes et résultats

Logiciel : Fiji (ImageJ 1.54p)

### 2.1 IHC

Pour chaque image : *Colour Deconvolution* (H DAB), composante DAB (`Colour\\\_2`), seuil 0–120 puis *Analyze > Measure* sur l’image entière (1 482 752 pixels). `%Area` = pixels sélectionnés / pixels totaux × 100

Le seuil couvre bien les glandes marquées et donne 0 % sur les trois contrôles techniques sans anticorps primaire, qui évaluent le signal non spécifique. La comparaison exige la même composante, le même seuil et la même aire mesurée sur `IHC\\\_POS\\\_01` les seuils 100 120 et 140 donnent 46,47 %, 50,15 % et 53,73 %

|Condition|Champ 1|Champ 2|Champ 3|Moyenne (%)|
|-|-:|-:|-:|-:|
|Négatif|0,000|0,000|0,000|0,00|
|Positif|50,150|51,176|48,554|49,96|
|Traité|18,743|20,695|24,520|21,32|

La baisse relative (positif − traité) / positif × 100 est de 57,33 %. Le marquage au-dessus de 120 n’est pas compté.

Preuves : [export Fiji](results/IHC_results.csv), [seuil](results/evidence/ihc_seuil.png), [étiquettes](results/evidence/ihc_resultats_etiquettes.png), [aires](results/evidence/ihc_resultats_aires.png).

**Essai des choix des laboratoires** (champs `\\\_01`, seuil 0–150), réalisé en Python et non dans Fiji le [script](scripts/essai_methodologique.py) reproduit d’abord exactement nos neuf valeurs Fiji à 0–120.

|Composante, seuil 0–150 (% de surface)|Négatif|Positif|Traité|
|-|-:|-:|-:|
|DAB (choix de Northbridge)|0,00|55,55|26,62|
|Hématoxyline (choix de Westhaven)|23,47|13,46|13,80|

Avec l’hématoxyline, le négatif dépasse le positif et la baisse disparaît : on mesure le contre-colorant, pas EpCAM avec le DAB passer de 0–120 à 0–150 augmente les surfaces et réduit la baisse de 62,6 % à 52,1 % pour ce couple de champs [Résultats complets](results/essai_methodologique.csv) et [validation sur les neuf champs](results/validation_fiji_python.csv)

### 2.2 Immunofluorescence et viabilité

**IF :** après séparation des canaux l’intensité moyenne du canal rouge (EpCAM) est mesurée sur l’image entière sans seuillage (0–255). Le négatif le positif et le traité donnent 1,58, 64,045 et 28,81, soit une baisse de 55,02 % du positif au traité.

**Comptage :** canaux vert (vivants) et rouge (morts) seuil 80–255 *Analyze Particles* : taille minimale 200 px², circularité 0–1, objets en bordure exclus, sans Watershed.

|Champ|Vivants|Morts|Total|Viabilité apparente (%)|
|-|-:|-:|-:|-:|
|Avant|52|5|57|91,23|
|Après|28|27|55|50,91|

La viabilité baisse de 40,32 points (44,20 % en relatif) le fond est inclus dans l’intensité IF, et une variation du nombre de cellules peut contribuer à la baisse. Les comptages dépendent du seuil manuel, de la taille minimale, de l’exclusion des bords et des cellules accolées

Preuves : [IF négatif](results/evidence/if_neg_resultat.png), [IF positif](results/evidence/if_pos_resultat.png), [seuil](results/evidence/viab_seuil.png), [paramètres](results/evidence/viab_particules.png), [vivants avant](results/evidence/viab_avant_vert.png), [morts avant](results/evidence/viab_avant_rouge.png), [après](results/evidence/viab_apres_vert_rouge.png).

Une [vérification en Python](scripts/verification_comptages.py) retrouve les quatre comptages et donne 28,81 pour `IF\\\_TRT\\\_01` ([tableaux](results/verification_python/)). Ces tableaux ne sont pas des exports Fiji.

Exports Fiji : [IF traité](results/fiji_exports/if_IF_TRT_01.csv) (28,813) ; comptages [vivants avant](results/fiji_exports/comptage_VIAB_BEFORE_vert.csv), [morts avant](results/fiji_exports/comptage_VIAB_BEFORE_rouge.csv), [vivants après](results/fiji_exports/comptage_VIAB_AFTER_vert.csv), [morts après](results/fiji_exports/comptage_VIAB_AFTER_rouge.csv). Ces quatre tables sont extraites, ligne pour ligne, des [exports bruts](results/fiji_exports/bruts/), qui cumulent les deux canaux et dont certains noms sont inexacts. L’export des morts avant traitement donne les mêmes 5 objets, mais des aires correspondant à un seuil de 75 au lieu de 80 (4 705 contre 4 525 px²) ; le nombre est inchangé.

### 2.3 Analyse des données et contrôle qualité

Le CSV brut n’a pas été modifié. La copie nettoyée passe de 34 à 32 lignes après suppression de deux doublons exacts (Northbridge `IHC\\\_NEG\\\_01` Westhaven `IHC\\\_NEG\\\_02`). La valeur manquante (Northbridge `IHC\\\_NEG\\\_02`) reste vide et la valeur impossible de 140 % (Westhaven `IHC\\\_TRT\\\_03`) est exclue sans remplacement Il reste donc 30 valeurs exploitables.

|IHC, moyenne (%)|Northbridge|Westhaven|Indépendante\*|
|-|-:|-:|-:|
|Négatif|0,00 (n = 2)|35,61 (n = 3)|0,00 (n = 3)|
|Positif|55,51 (n = 3)|15,48 (n = 3)|49,96 (n = 3)|
|Traité|30,68 (n = 3)|11,80 (n = 2)|21,32 (n = 3)|
|Baisse relative, positif → traité|44,7 %|23,8 %|57,3 %|

\* Mesures Fiji avec un seuil de 0–120 contre 0–150 pour les laboratoires : les valeurs absolues ne sont donc pas directement comparables.

Sans la valeur aberrante, Westhaven passe d’une hausse rapportée de 2,2 % à une baisse de 23,8 % : son résultat dépend fortement d’une seule mesure.

|IF, `mean\\\_red` (0–255)|Northbridge|Westhaven|Indépendante|
|-|-:|-:|-:|
|Négatif|25,99|1,58|1,58|
|Positif|25,99|64,045|64,045|
|Traité|25,99|28,81|28,81|

|Viabilité apparente (%)|Northbridge|Westhaven|Indépendante|
|-|-:|-:|-:|
|Avant (vivants / morts)|91,23 (52 / 5)|92,48 (123 / 10)|91,23 (52 / 5)|
|Après (vivants / morts)|50,91 (28 / 27)|64,29 (81 / 45)|50,91 (28 / 27)|

Nos mesures IF concordent avec Westhaven (baisse de 55,0 %) et nos comptages avec Northbridge (même taille minimale de 200 px²). Les valeurs IF de Northbridge proviennent du canal bleu (voir 3.2) aucun test statistique n’est appliqué les champs n’étant pas des réplicats biologiques.

!\[IHC](results/figures/ihc\_comparison.png)

!\[Viabilité](results/figures/viability\_comparison.png)

## 3\. Audit critique comparatif des laboratoires

Valeurs **rapportées par les laboratoires** non par notre groupe.

|Indicateur|Northbridge|Westhaven|
|-|-:|-:|
|IHC négatif (%)|0,00|35,61|
|IHC positif (%)|55,51|15,48|
|IHC traité (%)|30,68|15,82|
|IF négatif / positif / traité|25,99 / 25,99 / 25,99|1,58 / 64,045 / 28,81|
|Viabilité avant → après (%)|91,23 → 50,91|92,48 → 64,29|

### 3.1 IHC

* **Northbridge** mesure la composante DAB qui correspond au chromogène du marquage la moyenne positive et traitée et la baisse relative de 44,72 % concordent avec `measurements\\\_raw.csv`. Le contrôle négatif proche de zéro est cohérent la moyenne négative repose toutefois sur deux champs exportés l’un étant manquant.
* **Westhaven** mesure l’hématoxyline un contre-colorant nucléaire et l’interprète comme EpCAM ce choix n’est pas valide le contrôle sans anticorps primaire donne d’ailleurs un « signal » (35,61 %) supérieur au positif (15,48 %)
* **Incohérence d’export :** `IHC\\\_TRT\\\_03` vaut 140 % ce qui est impossible la moyenne traitée publiée (15,82 %) n’est pas obtenue avec cette valeur (54,53 %) ni sans elle (11,80 %, n = 2). Si les deux autres champs sont inchangés la moyenne publiée correspondrait à une troisième valeur d’environ 23,86 % Cette hypothèse calculée à partir de valeurs arrondies est invérifiable avec le dossier : la valeur n’est ni corrigée ni remplacée
* Le seuil 0–150 est identique pour tous les champs ce qui favorise la comparabilité mais aucun rapport ne le justifie

### 3.2 Immunofluorescence

* **Northbridge** utilise le canal bleu celui des noyaux alors qu’EpCAM est représenté en rouge. Une vérification de cohérence en Python (distincte des mesures Fiji) montre que les canaux bleus des trois images sont identiques pixel à pixel. Cette mesure ne peut donc révéler aucun effet la métrique est en outre nommée `mean\\\_red` dans le CSV.
* **Westhaven** utilise le canal rouge sans binarisation une approche adaptée ses valeurs indiquent une baisse de 55,0 % (positif vers traité) que son interprétation ne discute pas.

### 3.3 Viabilité

La viabilité apparente est vivants / (vivants + morts) × 100. Les pourcentages des deux rapports sont arithmétiquement corrects la taille minimale est la seule différence déclarée : 200 px² pour Northbridge, 0 px² pour Westhaven. Au même seuil sans filtre notre [script Python](scripts/verification_comptages.py) retrouve exactement les comptages de Westhaven (123/10 avant, 81/45 après) : l’écart s’explique par ce filtre. Sans filtre, des fragments ou du bruit peuvent être comptés comme cellules (123 contre 52 objets verts avant traitement). L’affirmation d’un comptage « exhaustif » n’est donc pas démontrée. Un filtre trop élevé peut à l’inverse exclure de petites cellules sans Watershed les cellules accolées peuvent être comptées une seule fois.

### 3.4 Bilan des affirmations

|Affirmation|Verdict|
|-|-|
|Northbridge : baisse du marquage IHC|Soutenue quant au sens ; l’ampleur dépend du seuil|
|Westhaven : l’IHC ne confirme pas la baisse|Non soutenue (hématoxyline, valeur impossible)|
|Northbridge : fluorescence inchangée|Non soutenue (canal bleu)|
|Westhaven : valeurs IF|Reproduites par nos mesures|
|Northbridge : comptages vivant/mort|Reproduits avec la même taille minimale|
|Westhaven : filtre nul = comptage exhaustif|Non démontrée|

## 4\. Évaluation FAIR

|Principe|Points positifs|Lacunes du dossier initial|Améliorations|
|-|-|-|-|
|**Findable**|Noms d’images explicites, CASE identifié|Pas d’identifiant persistant, de métadonnées descriptives ni d’index|README, `CITATION.cff`, archivage avec DOI (Zenodo)|
|**Accessible**|Formats lisibles avec des logiciels libres|Dossier distribué en archive, sans dépôt public ni conditions d’accès|Dépôt GitHub public, puis archive pérenne|
|**Interoperable**|TIFF, CSV, Markdown, notebook|Pas de dictionnaire de données, unités absentes du CSV, métriques mal nommées, notebook dépendant de Colab si les fichiers manquent|Dictionnaire, noms de métriques exacts, versions logicielles, `requirements.txt`|
|**Reusable**|Paramètres principaux déclarés, export brut fourni|Pas de licence, provenance incomplète (auteurs, dates, versions), pas de macros ni de masques, export comportant des anomalies|Licence autorisée par les ayants droit, macros Fiji, preuves visuelles, sommes SHA-256|

FAIR ne signifie pas exact : un dossier bien documenté peut contenir une méthode erronée. La publication sur GitHub améliore l’accès sans garantir la conservation à long terme.

**Dictionnaire de données** (`lab, image, condition, metric, value`) :

|Métrique|Définition attendue|Unité|
|-|-|-|
|`dab\\\_area\\\_pct`|Fraction de surface DAB sélectionnée|% (0–100)|
|`mean\\\_red`|Intensité moyenne du canal rouge|niveau de gris (0–255)|
|`live\\\_count`|Objets verts comptés|nombre|
|`dead\\\_count`|Objets rouges comptés|nombre|

Anomalies relevées dans le CSV brut (34 lignes) : deux doublons exacts une valeur manquante et une valeur hors plage. Le fichier source reste intact.

## 5\. Discussion générale

Les divergences s’expliquent surtout par des choix analytiques : composante de déconvolution, canal de fluorescence et filtre de taille. Des calculs justes ne garantissent donc pas une conclusion valide.

En IHC nos mesures vont dans le même sens que Northbridge avec une baisse plus forte (57,33 % contre 44,72 %). La différence de seuil peut y contribuer la concordance des IF avec Westhaven et des comptages avec Northbridge montre que chaque dossier contient des éléments reproductibles et des éléments à rejeter ces accords portent sur les mêmes images : ils attestent la reproductibilité de l’analyse non la réplication de l’expérience.

## 6\. Limites globales

* Les images et les traitements sont des simulations pédagogiques
* Les images IHC et IF traitées dérivent numériquement de champs positifs les champs ne sont pas des réplicats biologiques indépendants
* Aucun test statistique n’est réalisé
* Les fractions de surface et les intensités ne mesurent pas une concentration absolue d’EpCAM
* La viabilité repose sur un champ avant et un champ après : ni cinétique cellulaire ni effet causal ne peuvent être établis
* Aucune calibration physique n’est fournie : les tailles sont en pixels²

## 7\. Conclusion

Dans ces images simulées la surface DAB l’intensité rouge et la viabilité apparente sont plus faibles dans les champs traités ou après traitement ces observations ne démontrent ni une efficacité réelle ni un lien causal la mesure IHC de Westhaven et la fluorescence de Northbridge ne ciblent pas le signal EpCAM

## 8\. Reproduction et ressources

1. Ouvrir les images de [`images/`](images/) dans Fiji et appliquer les paramètres de la section 2
2. Reporter les 16 valeurs dans [`fiji\\\_results.csv`](fiji_results.csv)
3. Exécuter [`analysis\\\_starter.ipynb`](analysis_starter.ipynb) (Google Colab ; dépendances dans [`requirements.txt`](requirements.txt))
4. Depuis la racine : `python scripts/essai\\\_methodologique.py`, puis `python scripts/verification\\\_comptages.py`
* Sources : [Northbridge](NORTHBRIDGE_REPORT.md), [Westhaven](WESTHAVEN_MEMO.md), [CSV brut](measurements_raw.csv), [empreintes des images](images_SHA256SUMS.txt)
* Tableaux : [données nettoyées](results/measurements_clean.csv), [comparaison](results/comparison_all.csv), [IHC](results/ihc_summary.csv), [viabilité](results/viability_summary.csv)
* Figures : [IHC](results/figures/ihc_comparison.png), [viabilité](results/figures/viability_comparison.png)
* 

**Assistance par IA : L’utilisation des outils d’IA est restée limitée et ponctuelle, en particulier celle de Claude (Anthropic) ces outils ont apporté une aide dans certaines tâches ciblées, notamment le guidage de quelques manipulations sous Fiji/ImageJ et l’assistance à la préparation ou à l’ajustement de certains scripts Python. ChatGPT (OpenAI) a également été utilisé ponctuellement comme outil d’assistance les membres du groupe ont réalisé et vérifié les analyses contrôlé les résultats et restent responsables des choix méthodologiques de leur interprétation et des conclusions du rapport.**

