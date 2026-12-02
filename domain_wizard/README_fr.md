# Assistant de domaines MOLOCH

> Cette page décrit l'assistant de domaines tel qu'il était avant l'assistant à quatre onglets. Ce qui a changé : la page est maintenant l'onglet 2 de l'assistant (`www/domain.html`), lancé avec `./wizard.sh` ; le cadre « Répertoires », `wizard_dirs.json` et `wizard_admin.key` n'existent plus (les répertoires sont ceux de l'onglet 1) ; à leur place il y a le cadre des options physiques, et « Charger un premoloch.inp » est devenu « Domaine existant ». Voir [doc/WIZARD_fr.md](../doc/WIZARD_fr.md).

Autres langues : [English](README.md) · [italiano](README_it.md)

Version 1.9, telle qu'incluse dans le paquet moloch360.

Une page web pour dessiner sur une carte le domaine d'une simulation MOLOCH (CNR-ISAC), dans le style du
WRF Domain Wizard, et un script qui crée le domaine : fichiers d'entrée, modèle compilé pour cette grille,
scripts de lancement. En plus du domaine, l'assistant prend le nombre de nœuds et de cœurs, et ajuste le
nombre de points de grille à la règle de MOLOCH.

## La règle de MOLOCH

Dans MOLOCH, la grille et la décomposition MPI sont fixées à la compilation (`gnlon`, `gnlat`, `nprocsx`,
`nprocsy` de `dimensions.inc`, que moloch360 génère à partir de `moloch360.inp`). Chaque processus
travaille sur un sous-domaine de `(gnlon − 2) / nprocsx + 2` par `(gnlat − 2) / nprocsy + 2` points ; dans
chaque direction, `(N − 2)` doit donc être un multiple du nombre de processus, et le quotient
`(N − 2) / nprocs` doit être pair. L'assistant prend le nombre de points demandé et le déplace vers la
valeur la plus proche qui respecte la règle (ou vers la suivante vers le haut ou vers le bas).

## Utilisation

La page est servie par le serveur du visualiseur : `http://localhost:8765/wizard/`
(`zarr_viewer/www/wizard` est un lien vers `www/`). La page n'a pas besoin du réseau ; le bouton de
compilation a besoin du serveur du visualiseur.

La page part toujours du domaine `slapis_4km` (646 × 458 × 60 points, 4 km, 6 nœuds × 28 cœurs,
décomposition 14 × 12).

- **Domaine** : type de grille, centre, largeur et hauteur. Sur la carte : faire glisser le domaine pour le
  déplacer, faire glisser un coin pour le redimensionner autour de son centre, faire glisser la carte pour
  déplacer la vue, molette pour zoomer, double clic pour cadrer le domaine.
- **Grille** : la résolution est donnée soit par `DLAT` en degrés, soit en km, selon le choix fait avec
  "Résolution donnée par". Avec `DLAT`, le champ des km et `DLON` ne peuvent pas être modifiés ; avec les
  km, `DLAT` et `DLON` ne peuvent pas être modifiés. Les autres valeurs sont calculées (`DLON` à partir de
  `DLAT` et de la latitude du centre). Puis points voulus, niveaux.
- **Processeurs** : nœuds, cœurs par nœud, processus MPI ("tous les cœurs" met nœuds × cœurs par nœud),
  décomposition `nprocsx × nprocsy` (automatique, ou toute paire dont le produit est le nombre de
  processus), sens de l'ajustement. Un cadre montre la proposition, par exemple
  `6 nodes × 28 cores = 168`, décomposition `14 × 12`, avec les deux quotients.
- **Charger un premoloch.inp** : coller le bloc `&PARAM_PREMOLOCH` d'un fichier existant (aussi d'un
  `moloch360.inp`) pour montrer ce domaine.
- **Résultat** : points ajustés, décomposition, points par sous-domaine, processus par nœud, étendue,
  coins, nom de l'exécutable, et un aperçu des valeurs sous la forme de trois fichiers portant les noms de
  la distribution ISAC (`premoloch.inp`, `dimensions.inc`, `moloch_job.sh`). Dans moloch360, les deux
  premiers sont un seul fichier, `moloch360.inp`, écrit par `make_domain.sh` (voir plus bas) : l'aperçu
  montre les mêmes valeurs. `SOIL_LEV0` contient les `NLEVG` premières profondeurs du sol de la
  configuration de référence (13 au plus), parce que premoloch les compte pour obtenir le nombre de niveaux
  du sol.

## Répertoires

Les répertoires viennent de `config/moloch360.conf` du paquet :

| Répertoire | Clé de `moloch360.conf` | Variable pour `make_domain.sh` |
|---|---|---|
| Répertoire des domaines (où `NAME/` est créé) | `DOMAIN_DIR` | `MOLOCH_DOMAIN_DIR` |
| Données statiques lues par premoloch | `STATIC_DATA` | `MOLOCH_GEO_DIR` |
| Données GFS, un sous-répertoire `YYYYMMDDHH` par simulation | `INIT_DATA` (sous-répertoire `GFS`) | `MOLOCH_GFS_DIR` |
| Répertoire des simulations (valeur par défaut de `main.sh`) | `RUN_DIR` | `MOLOCH_RUNS_DIR` |
| Répertoire du visualiseur où sont écrites les archives Zarr | `ZARR_WWW` | `VIEWER_WWW` |

Les scripts d'un domaine lisent `moloch360.conf` à chaque démarrage : quand un répertoire y change, il
n'est pas nécessaire de les créer de nouveau. Les variables de la troisième colonne donnent à
`make_domain.sh` un autre répertoire pour un seul domaine ; celui-ci est alors écrit tel quel dans les
scripts du domaine. Les sources du modèle sont toujours celles du paquet.

Le cadre "Répertoires" de la page, au-dessus de celui de la compilation, propose les répertoires de
`moloch360.conf`. Pour en proposer d'autres, créer `wizard_dirs.json` dans ce répertoire (une liste par
rôle, première entrée = valeur par défaut ; il est relu à chaque requête), ou utiliser le bouton "Modifier
la liste des répertoires" de la page : un répertoire par ligne pour chaque rôle, enregistrés seulement avec
la clé d'administration écrite dans `wizard_admin.key` (un fichier lisible seulement par le propriétaire de
l'installation ; s'il manque ou fait moins de 8 caractères, la modification depuis la page est désactivée).
Dans la page, les répertoires sont choisis dans des listes, pas saisis, et le serveur vérifie que chacun
existe. La raison est que la page n'a pas de mot de passe : quiconque peut atteindre le port du serveur
peut lancer une compilation en tant que l'utilisateur qui exécute le serveur.

## Compiler le modèle pour le domaine

Le cadre "Compiler le modèle pour ce domaine" prend un nom de domaine (valeur par défaut `slapis_4km`) et
crée `NAME` dans le répertoire des domaines, en le créant si nécessaire :

- `bin/` : l'exécutable du modèle compilé pour cette grille et cette décomposition, `premoloch`,
  `postmoloch`, `convert_shf_to_grib2`. Ils sont compilés dans `BUILD_DIR` par le Makefile du paquet et
  copiés ici ;
- `config/` : seulement les fichiers d'entrée. `moloch360.inp` contient la décomposition MPI
  (`&PARAM_DIMENSIONS`), la grille (`&PARAM_PREMOLOCH`) et les paramètres de la simulation (`&MODEL`). Les
  deux premiers groupes sont écrits par l'assistant ; le groupe `&MODEL` est conservé à partir d'un fichier
  existant, ou copié de l'exemple du paquet avec le `dtstep` indicatif (à vérifier). Quand la grille ou la
  décomposition change, l'ancien fichier est conservé dans `log/` sous le nom
  `moloch360.inp.before_DATE`. `postmoloch.inp` est copié de l'exemple du paquet s'il n'existe pas encore
  (à vérifier ; un fichier existant n'est pas modifié). La première simulation sur le domaine laisse aussi
  ici `land_par.bin` et `model_param_constant.bin` (voir plus bas) ;
- `scripts/` : tout ce qu'il faut pour lancer : `main.sh` et `campaign.sh` (voir plus bas), les jobs Slurm
  `moloch_job.sh`, `postmoloch_job.sh` (post-traitement parallèle, même partition, mêmes nœuds et processus
  que le modèle) et `zarr_job.sh` (archive Zarr pour le visualiseur, sur un nœud), `get_gfs.sh` (données
  GFS pour la zone du domaine) et des copies de `run_premoloch.sh`, `run_moloch.sh`, `post_instant.sh`
  venant de `script/` du paquet ;
- `log/` : `build.log`, `build_tools.log`, `wizard.log`, `build.status`, et les journaux des simulations :
  un répertoire par simulation (`main.log`, `premoloch.log`, `slurm_model_ID.out`, `slurm_post_ID.out`,
  `slurm_zarr_ID.out`) et `campaign_DATE_TIME.log` ;
- `domain.txt` : les paramètres et les répertoires utilisés.

Deux façons, même résultat :

- le **bouton** de la page : le serveur du visualiseur (`zarr_viewer/serve.py`) passe les requêtes sous
  `/wizard/api/` à `wizard_api.py`, qui lance `make_domain.sh` et rend compte de son avancement. Il
  n'exécute aucune commande arbitraire : seulement un nom de domaine vérifié et des paramètres numériques,
  une compilation à la fois ;
- la **ligne de commande** : `make_domain.sh NAME key=value ...` (la page montre la commande exacte pour le
  domaine courant). `gen_files.js` calcule les valeurs avec le même code que la page, exécuté avec le shell
  `js`.

Un exécutable déjà présent n'est pas recompilé (`FORCE=1 make_domain.sh ...` pour recompiler).

La grille et la décomposition ne se changent pas à la main dans `moloch360.inp` : on crée de nouveau le
domaine avec `make_domain.sh`, pour que le fichier d'entrée, l'exécutable et le job Slurm utilisent les
mêmes valeurs.

### main.sh : toute la chaîne

`domain/NAME/scripts/main.sh YYYYMMDDHH [HOURS] [RUN_DIR] [LABEL]` exécute une prévision du début à la
fin : données GFS et `premoloch` sur le front-end, puis trois jobs Slurm enchaînés (modèle,
post-traitement, Zarr), chacun ne démarrant que si le précédent s'est bien terminé. Le répertoire de la
simulation (valeur par défaut : `RUN_DIR/NAME_YYYYMMDDHH`) reçoit sa propre copie des fichiers d'entrée
dans `config/` ; les jobs sont ceux de `scripts/` du domaine. Les journaux vont dans
`domain/NAME/log/<nom du répertoire de la simulation>/` ; un utilisateur qui ne peut pas écrire dans le
répertoire du domaine les trouve dans le répertoire de la simulation, dans `log/`. `STEPS="post zarr"`
répète seulement certaines étapes, `ZARR_OUT=dir` écrit l'archive Zarr dans un autre répertoire du
visualiseur.

**Les données GFS** sont dans le répertoire GFS, un sous-répertoire par simulation :
`INIT_DATA/GFS/YYYYMMDDHH/GFS_YYYYMMDDHH+FFF.grib2`. `scripts/get_gfs.sh YYYYMMDDHH HOURS` le remplit : les
simulations des 8 derniers jours viennent du filtre NOMADS (seulement la zone du domaine), les plus
anciennes de l'archive publique de la NOAA sur AWS (fichier global découpé avec `wgrib2` et supprimé
aussitôt). Le répertoire est partagé par tous les domaines : un fichier déjà présent n'est utilisé que si
sa zone couvre le domaine (vérifié avec `wgrib2`) ; sinon il est téléchargé de nouveau sur la zone qui
contient les deux. `GFS_BASE=dir` utilise un autre répertoire de base (nécessaire aux utilisateurs qui ne
peuvent pas écrire dans le répertoire partagé), `GFS_DIR=dir` un répertoire qui contient déjà les fichiers
de la simulation.

**Champs constants.** `land_par.bin` et `model_param_constant.bin` ne dépendent que de la grille.
premoloch les calcule à partir des jeux de données globaux lors de la première simulation sur un domaine,
et `main.sh` les copie ensuite dans `config/` du domaine ; dans les simulations suivantes, ils sont liés
depuis cet endroit et premoloch les lit au lieu de les calculer (la vérification est : les deux fichiers
présents dans `config/`). `make_domain.sh` les supprime quand la grille du domaine change. Les fichiers
d'entrée écrits avec les champs liés ne diffèrent de ceux de la première simulation que par le dernier
chiffre de la simple précision (la pression de 0.05 Pa au plus dans le test).

### campaign.sh : une simulation par jour sur une période

`domain/NAME/scripts/campaign.sh [START] [END] [EXPERIMENTS]` (valeurs par défaut
`20260601 20260930 "td:2 td-kf:3"`, expériences sous la forme `name:nconvtype`) exécute `main.sh` pour
chaque jour et chaque expérience, une expérience après l'autre. Les fichiers GFS sont récupérés avec
`scripts/get_gfs.sh` et conservés dans le répertoire GFS, où les deux expériences les trouvent. Quand
l'archive Zarr d'une simulation est écrite, `model/`, `premodel/` et `post/` sont supprimés : seule
l'archive Zarr est archivée. Les simulations sont dans `RUN_DIR/NAME_<expérience>_YYYYMMDDHH` (fichier
`DONE` ou `FAILED`) ; le journal de la campagne est `log/campaign_DATE_TIME.log`. La campagne peut être
arrêtée et relancée : les jours terminés sont sautés. Les options (`HH`, `HRUN`, `NPAR`, `MAXQ`, `NIGHT`,
`KEEP_MODEL`, `STEPS`) sont décrites en tête du script.

## Comment les valeurs sont calculées

Tiré des sources de MOLOCH (`common_routines.F90`, `premoloch.F90`, `moloch_module.F90`) :

- les points T sont en `ALON0 + (i−1)·DLON`, `ALAT0 + DLAT/2 + (j−1)·DLAT` ; `(ALON0, ALAT0)` est le coin
  SO (point V), en coordonnées tournées ;
- la grille est tournée quand `|X0| > 0.01` ou `|Y0| > 0.01` ; `(X0, Y0)` est le centre de rotation ;
- **grille non tournée** : `X0 = Y0 = 0`, `ALON0 = centre − (NLON−1)/2·DLON`,
  `ALAT0 = centre − NLAT/2·DLAT`, et `DLON = DLAT / cos(latitude of the centre)` pour que les mailles y
  soient carrées ;
- **grille tournée** : `X0, Y0` = centre du domaine, `DLON = DLAT`, `ALON0 = −(NLON−1)/2·DLON`,
  `ALAT0 = −NLAT/2·DLAT` ;
- `DLAT = resolution in km / 111.195`, arrondi à 4 décimales ;
- décomposition automatique : la paire `nprocsx × nprocsy` qui donne les sous-domaines les plus proches
  d'un carré.

Avec les valeurs de départ, la page donne exactement la configuration `slapis_4km` (646 × 458 points,
`DLON=0.0375`, `DLAT=0.036`, `ALON0=-7.2007`, `ALAT0=7.82`, 14 × 12 processus sur 6 nœuds).

Le pas de temps et la durée de calcul affichés ne sont que des indications, mises à l'échelle à partir de
la simulation de référence de Niamey (342 × 338 × 60, 4 km, `dtstep` 45 s, 80 processus : 48 h de prévision
en 1056 s) : le pas de temps varie comme la maille, la durée de calcul comme points × pas / processus.

## Fichiers

| Fichier | Rôle |
|---|---|
| `www/index.html` | la page |
| `www/core.js` | calculs de la grille, de la rotation et de la décomposition |
| `www/app.js` | interface et carte |
| `www/world.json` | carte du monde (produite par `make_world.py`) |
| `make_world.py` | produit `world.json` à partir des fichiers Natural Earth 1:50m de `geo/` |
| `../script/make_domain.sh` | crée le répertoire d'un domaine : fichiers d'entrée, exécutables, scripts |
| `../script/main_template.sh`, `../script/campaign_template.sh`, `../script/gfs_template.sh` | modèles de `scripts/main.sh`, `scripts/campaign.sh` et `scripts/get_gfs.sh` de chaque domaine |
| `../script/gen_files.js` | calcule les valeurs en ligne de commande (utilisé par `make_domain.sh`) |
| `wizard_api.py` | côté serveur du bouton de compilation (chargé par `zarr_viewer/serve.py`) |
| `wizard_dirs.json` | facultatif : répertoires proposés dans le cadre "Répertoires" à la place de ceux de `moloch360.conf` |
| `wizard_admin.key` | facultatif : clé demandée par la page pour modifier `wizard_dirs.json` (non servie par le serveur web) |
| `test_core.js`, `test_app.js` | tests, exécutés avec le shell SpiderMonkey : `js test_core.js`, `js test_app.js` |

Le JavaScript est écrit en ES5 pour pouvoir être exécuté sur le serveur avec l'ancien shell `js` :
`test_core.js` vérifie les calculs par rapport à la configuration de référence, `test_app.js` exécute
l'interface avec un faux document (démarrage, champs, souris sur la carte, chargement d'une namelist).

## Limites

- la carte est une simple projection latitude–longitude ; près des pôles et à travers la ligne de
  changement de date, elle n'est pas utilisable ;
- une grille tournée est toujours centrée sur son centre de rotation ; une namelist chargée avec un autre
  choix est recentrée, et la page le signale ;
- les niveaux verticaux, les niveaux du sol et les autres paramètres de la namelist ne sont pas gérés ;
- les tests s'exécutent sans navigateur : le dessin à l'écran n'a pas été vérifié automatiquement.

Données de la carte : Natural Earth, domaine public (naturalearthdata.com).
