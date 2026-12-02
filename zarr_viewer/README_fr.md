# Visualiseur Zarr de MOLOCH

Autres langues : [English](README.md) · [italiano](README_it.md)

Version 1.0, telle qu'incluse dans le paquet moloch360.

Un petit visualiseur web pour les prévisions du modèle MOLOCH (CNR-ISAC). La sortie de `postmoloch` est mise
une seule fois dans une archive [Zarr](https://zarr.dev) ; le navigateur lit ensuite les blocs Zarr
directement par HTTP et dessine les cartes. Il n'y a ni serveur de cartes ni bibliothèque JavaScript : une
page HTML, un serveur de fichiers statiques.

Il a été écrit au LaMMA pour la formation SLAPIS (Florence, novembre–décembre 2026) afin de regarder les
simulations sur le Sahel et de comparer les expériences entre elles et avec l'estimation de pluie par
satellite TAMSAT.

## Ce qu'il fait

- cartes de tous les champs de la simulation : champs de surface, niveaux de pression, niveaux du sol ;
- pluie : horaire, sur une fenêtre glissante de 3, 6, 12 ou 24 h, cumulée depuis le début de la simulation ;
- vent : vitesse en couleurs, direction par des flèches ou des barbules OMM, en m/s, km/h ou kt ;
- palettes : les palettes à classes des cartes du LaMMA (pluie, vent, température, pression, couverture
  nuageuse, humidité) et des palettes continues, avec la légende au-dessus de la carte ;
- zoom (molette ou boutons) et déplacement (glisser avec le bouton gauche), valeur sous le curseur, série
  temporelle au point cliqué, animation ;
- couches statiques : côtes, frontières, provinces, fleuves, lacs, routes principales, villes, graticule ;
- `compare.html` : deux cartes côte à côte, synchronisées (variable, échéance, zoom, palette, options,
  curseur) ;
- interface en français, en italien et en anglais.

## Contenu

| Fichier | Rôle |
|---|---|
| `parts2zarr.py` | parties Zarr écrites par `postmoloch` → archive Zarr, et mise à jour de la liste des simulations |
| `grib2zarr.py` | fichiers GRIB2 d'une simulation → archive Zarr, et mise à jour de la liste des simulations |
| `zarr_job.sh` | job Slurm qui exécute l'un des deux sur un nœud |
| `tamsat2zarr.py` | pluie journalière TAMSAT → archive Zarr sur le domaine du modèle |
| `make_layers.py` | couches statiques pour la zone couverte par les archives (appelé par les deux convertisseurs) |
| `get_geo.sh` | télécharge les fichiers Natural Earth nécessaires à `make_layers.py` |
| `serve.sh`, `serve.py` | serveur HTTP pour le répertoire `www` |
| `www/index.html` | le visualiseur |
| `www/compare.html` | deux visualiseurs côte à côte |
| `www/wizard` | lien vers la page de l'assistant de domaines (`../domain_wizard/www`) |
| `requirements.txt` | paquets Python |

Créés quand les outils sont exécutés, et absents du dépôt : `venv/`, `geo/`, `tamsat/`, `www/data/`,
`www/stores.json`, `www/layers.json`.

## Prérequis

- Python 3.6 ou plus récent. `parts2zarr.py` n'a besoin de rien d'autre. `grib2zarr.py`, `tamsat2zarr.py` et
  `make_layers.py` ont besoin des paquets de `requirements.txt` (numpy, xarray, zarr version 2, numcodecs,
  netCDF4 ; netCDF4 n'est nécessaire qu'à `tamsat2zarr.py`) ;
- pour `grib2zarr.py` seulement : les outils en ligne de commande d'ecCodes `grib_ls` et `grib_set` dans le
  `PATH` (`source ../script/m360_env.sh` les y met). Aucune bibliothèque GRIB pour Python n'est nécessaire ;
- un navigateur récent (Firefox, Chrome, Edge, Safari) : la page utilise `DecompressionStream`.

## Installation

Dans le répertoire `zarr_viewer` du paquet :

```
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh                      # couches Natural Earth, environ 100 Mo, une seule fois
```

Le répertoire servi par le visualiseur, où les archives sont écrites, est `ZARR_WWW` de `moloch360.conf`
(`zarr_viewer/www` s'il est laissé vide).

## Mettre une simulation dans le visualiseur

Il y a deux façons de faire ; les deux donnent une archive avec la même structure et les mêmes noms de
variables.

### Directement depuis postmoloch

Avec `OUTPUT_FORMAT_ZARR = .T.` dans `postmoloch.inp`, `postmoloch` écrit aussi chaque champ sous forme de
bloc Zarr compressé, dans le répertoire `zarr_parts` du post-traitement : un sous-répertoire par échéance,
avec les blocs et un index. Quand toutes les échéances sont terminées :

```
python3 parts2zarr.py PARTS_DIR [WWW_DIR] [LABEL]
```

- `PARTS_DIR` : le répertoire `post/zarr_parts` de la simulation ;
- `WWW_DIR` : répertoire servi par le visualiseur, `./www` par défaut ;
- `LABEL` : nom court de l'expérience (lettres, chiffres, `-`, `_`). Il est nécessaire pour garder plusieurs
  simulations ayant la même date de début, et il est affiché dans le menu du visualiseur.

Les blocs ne sont pas relus : ils sont liés dans l'archive (liens physiques ; copiés si les deux répertoires
sont sur des disques différents) et les métadonnées sont écrites. Cela prend quelques secondes. Les valeurs
sont celles sur 32 bits du post-traitement, sans l'arrondi sur 16 bits des fichiers GRIB2.

### À partir des fichiers GRIB2

```
source ../script/m360_env.sh      # met grib_ls et grib_set dans le PATH
venv/bin/python grib2zarr.py [-j N] GRIB2_DIR [WWW_DIR] [LABEL]
```

- `GRIB2_DIR` : répertoire contenant les fichiers `moloch_YYYYMMDDHH_*.grib2`, un par échéance
  (`post/grib2` pour tous les champs, `post/grib2_shf` pour les seuls champs de surface) ;
- `-j N` : lit N fichiers GRIB2 en même temps.

Dans les deux cas, le résultat est `WWW_DIR/data/moloch_YYYYMMDDHH[_LABEL].zarr`. La simulation est ajoutée à
`WWW_DIR/stores.json` et `WWW_DIR/layers.json` est reconstruit pour la zone couverte par toutes les archives
(`parts2zarr.py` ne le reconstruit que si les paquets Python de `requirements.txt` sont disponibles). Refaire
une simulation avec la même date et la même étiquette la remplace.

Pour retirer une simulation du visualiseur, supprimer son répertoire `.zarr` et son entrée dans
`stores.json`.

### Sur le cluster, avec Slurm

`zarr_job.sh` fait le même travail sur un nœud de calcul :

```
sbatch zarr_job.sh GRIB2_DIR [LABEL] [WWW_DIR]
```

Si le répertoire `zarr_parts` se trouve à côté de `GRIB2_DIR`, il exécute `parts2zarr.py` ; sinon il exécute
`grib2zarr.py`, en lisant les fichiers GRIB2 en parallèle (un fichier par cœur). `WWW_DIR` est `ZARR_WWW` de
`moloch360.conf` par défaut.

Slurm exécute une copie du script, qui ne peut pas trouver le paquet par elle-même. `make_domain.sh` écrit le
chemin du paquet dans la copie qu'il fait pour chaque domaine (`domain/NAME/scripts/zarr_job.sh`), et c'est
celle que l'on utilise normalement :

```
sbatch /path/to/domain/NAME/scripts/zarr_job.sh $PWD/post/grib2 tiedtke
```

Pour soumettre directement le fichier de ce répertoire, indiquer le script d'environnement :

```
sbatch --export=ALL,M360_ENV=/path/to/moloch360/script/m360_env.sh zarr_job.sh GRIB2_DIR [LABEL]
```

La sortie du job est dans `slurm_zarr_<jobid>.out`, dans le répertoire où `sbatch` a été tapé ; elle se
termine par `grib2zarr exit code: 0` et le temps écoulé. Le job n'utilise qu'un nœud parce que les
convertisseurs sont des programmes Python et non MPI. `WWW_DIR` doit être accessible en écriture à
l'utilisateur qui soumet le job, et visible depuis les nœuds de calcul. Pour un autre cluster, modifier les
lignes `#SBATCH` (partition, cœurs) en tête du script.

Mesuré avec `grib2zarr.py` sur le domaine de Niamey (342 × 338), avec 146 champs par échéance
(`post/grib2`) : 7 échéances en 49 s (archive de 0,3 Go), 49 échéances en 273 s (archive de 1,7 Go).

## Pluie TAMSAT

```
venv/bin/python tamsat2zarr.py YYYYMMDDHH NDAYS [WWW_DIR]
```

Télécharge les estimations journalières de pluie TAMSAT v3.1 (Université de Reading, 0,0375°) qui recouvrent
une simulation qui commence à `YYYYMMDDHH` et dure `NDAYS` jours, les découpe sur la zone des archives MOLOCH
ayant la même date de début (il doit déjà y en avoir au moins une) et écrit
`WWW_DIR/data/tamsat_YYYYMMDDHH.zarr`. Les fichiers NetCDF d'origine restent dans `tamsat/`.

Un jour TAMSAT D est la pluie de 06 UTC de D à 06 UTC de D+1. Dans l'archive, le temps est la fin du jour, en
heures depuis le début de la simulation ; le jour qui se termine à +30 h est donc comparé à la « pluie en
24 h » du modèle à +30 h. Variables : `rfe` (les 24 h) et `rfe_acc` (somme des jours qui commencent après le
début de la simulation).

## Démarrer le visualiseur

```
./serve.sh [PORT]                 # port 8765 par défaut, sur 127.0.0.1 seulement
BIND=0.0.0.0 ./serve.sh           # sur toutes les interfaces réseau
```

Ouvrir ensuite `http://localhost:8765/` (une carte), `http://localhost:8765/compare.html` (deux cartes) ou
`http://localhost:8765/wizard/` (assistant de domaines). `BIND` doit être sur la même ligne que la commande.

Si le port du serveur n'est pas accessible depuis votre ordinateur, ouvrir un tunnel ssh et le laisser
ouvert :

```
ssh -L 8765:127.0.0.1:8765 USER@SERVER
```

et utiliser `http://localhost:8765/`. Une page vide ou un dépassement de délai signifient presque toujours
que le tunnel est fermé.

`serve.py` est le serveur de fichiers standard de Python avec un thread par connexion (le serveur de
Python 3.6 traite une connexion à la fois et est bloqué par une connexion inactive du navigateur) et sans
mise en cache de la page et des listes. Il transmet aussi les requêtes de la page de l'assistant à
`domain_wizard/wizard_api.py`. Pour le visualiseur seul, n'importe quel serveur web qui sert des fichiers
statiques peut être utilisé à sa place : publier le répertoire `www`.

## Utiliser le visualiseur

- **Prévision** : les simulations de `stores.json`, avec la date de début, l'étiquette et la durée.
- **Variable** : pluie, vent, surface, niveaux de pression, sol. Un menu des niveaux apparaît quand il le
  faut.
- **Échéance** : curseur ou ▶ pour l'animation ; l'étiquette donne l'heure de prévision et l'heure de
  validité (UTC).
- **Palette** : « automatique » utilise la palette à classes du LaMMA pour la variable, quand il y en a une ;
  les autres entrées sont des palettes continues. Options : échelle fixe sur toute la simulation, palette
  inversée, lissage.
- **Vent sur la carte** : aucun, flèches ou barbules, dessinés par-dessus n'importe quelle variable.
- **Couches** : couches statiques affichées ou non.
- **Souris** : molette ou +/− pour le zoom, glisser avec le bouton gauche pour déplacer, double-clic ou ⟲
  pour le domaine entier, clic pour la série temporelle au point. La valeur sous le curseur suit le pointeur.
- **compare.html** : chaque carte a ses propres commandes ; quand « Synchroniser » est coché, ce qui est fait
  sur une carte est répété sur l'autre. Le temps est synchronisé par heure de validité : une archive qui n'a
  pas cette heure reste où elle est. Entre une simulation du modèle et TAMSAT, la « pluie en 24 h » est
  associée à `rfe` et le cumul total à `rfe_acc`.

## Fonctionnement

`postmoloch` (fichier `src/common/write_zarr_part.F90` du paquet) écrit chaque champ sous forme d'un bloc de
nombres flottants 32 bits little-endian compressés avec zlib, et une ligne d'index avec le nom, les unités et
le niveau qu'ecCodes donne au message GRIB2 codé à partir du même champ. `parts2zarr.py` lit les index de
toutes les échéances et écrit les métadonnées de l'archive autour des blocs.

`grib2zarr.py` prend les métadonnées de chaque message GRIB dans `grib_ls -j`, et les valeurs en réécrivant
le fichier avec `grib_set -r -s packingType=grid_ieee` : la section 7 de chaque message est alors une simple
suite de nombres flottants 32 bits big-endian, lue avec numpy. Les champs sont rassemblés dans un Dataset
xarray et écrits avec `to_zarr`.

Structure d'une archive (Zarr version 2, métadonnées consolidées dans `.zmetadata`, zlib niveau 5, nombres
flottants 32 bits, latitudes du sud au nord) :

| Champs | Dimensions | Blocs |
|---|---|---|
| un seul niveau | `(time, lat, lon)` | un par échéance |
| niveaux de pression | `(time, plev, lat, lon)` | un par échéance et par niveau |
| niveaux du sol | `(time, depth, lat, lon)` | un par échéance et par niveau |

`time` est en heures depuis le début de la simulation (attribut global `init`). Chaque variable a `long_name`,
`units` et, par niveau, `range_min` et `range_max` sur toute la simulation (utilisés pour l'échelle de
couleurs fixe). `tp` est la pluie de la dernière heure et `tp_acc`, ajoutée par les convertisseurs, sa somme
depuis le début. Les archives s'ouvrent aussi avec `xarray.open_zarr(path, consolidated=True)`.

Un bloc est une carte entière, donc la page télécharge exactement la carte qu'elle affiche : elle récupère
`store/variable/t.0.0` (ou `t.l.0.0`), le décompresse avec `DecompressionStream("deflate")` et le dessine
sur un canvas. La vitesse du vent, la pluie sur les fenêtres glissantes et l'association avec TAMSAT sont
calculées dans le navigateur. Dans `compare.html`, la page est chargée deux fois dans deux cadres, qui
échangent les actions de l'utilisateur avec `postMessage`.

## Limites

- uniquement des grilles régulières latitude–longitude parcourues du sud au nord ; `grib2zarr.py` ne gère
  pas les bitmaps de valeurs manquantes ;
- les paramètres GRIB qu'ecCodes ne sait pas nommer reçoivent un nom dans la table `UNKNOWN` des deux
  convertisseurs (`tp`, `evap`, `snow` : noms choisis ici d'après les tables de paramètres de l'OMM) ou
  `pD_C_N` ;
- le champ que postmoloch code comme « température virtuelle » (`vtmp`) a des valeurs entre 0 et 15 : c'est
  probablement une autre grandeur ; il est affiché tel quel ;
- la série temporelle en un point lit une carte entière par échéance ;
- les pages ont été développées sur un serveur sans navigateur et vérifiées à l'usage, non par des tests
  automatiques.

## Sources des données et crédits

- Modèle MOLOCH : CNR-ISAC, Bologne.
- Palettes à classes : reprises des légendes des cartes des modèles du LaMMA (www.lamma.toscana.it).
- Couches statiques : Natural Earth, domaine public (naturalearthdata.com).
- Estimations de pluie : TAMSAT Research Group, Université de Reading (www.tamsat.org.uk).

Le visualiseur est distribué avec le paquet moloch360 : voir le fichier `LICENSE` à sa racine.
