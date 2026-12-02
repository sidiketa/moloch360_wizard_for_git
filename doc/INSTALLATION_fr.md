# moloch360 – guide d'installation

Autres langues : [English](INSTALLATION.md) · [italiano](INSTALLATION_it.md)

Ce guide va d'un clone du paquet à la première prévision. Il y a huit étapes ; les cinq premières se font
une seule fois, les trois dernières pour chaque domaine ou chaque simulation.

Les étapes 3, 4 et 6 se font en une seule fois avec l'installation guidée, depuis le répertoire du paquet :

```
./install.sh          # ou : python3 install.py
```

Elle demande la configuration, compile ecRad et les programmes et propose un domaine de test, que l'on peut
créer tel quel, modifier ou sauter. Les étapes ci-dessous décrivent les mêmes choses faites à la main.

| Étape | Quoi | Durée |
|---|---|---|
| 1 | Vérifier les prérequis | – |
| 2 | Se procurer ecCodes et les données | selon le téléchargement (environ 47 Go) |
| 3 | Cloner le paquet et écrire `moloch360.conf` | quelques minutes |
| 4 | Compiler ecRad et les outils | environ 4 minutes |
| 5 | Préparer le visualiseur (facultatif) | quelques minutes, plus 100 Mo de téléchargement |
| 6 | Créer un domaine | environ 1 minute |
| 7 | Lancer une prévision | selon le domaine |
| 8 | Regarder les résultats | – |

Dans la suite, `M360` désigne le répertoire du paquet.

## 1. Prérequis

Ils doivent déjà être présents sur la machine :

| Quoi | À quoi cela sert | Notes |
|---|---|---|
| Compilateur Fortran avec MPI | compiler et faire tourner le modèle | testé : ifort 19.0.3 avec OpenMPI 4.0.3 |
| GNU make, bash, awk | compilation et scripts | |
| zlib (`libz`) | blocs Zarr écrits par postmoloch | en général déjà dans le système |
| Python 3.6 ou plus récent | assemblage des archives Zarr, serveur web | |
| `js` (shell SpiderMonkey) | calculs de la grille dans `make_domain.sh` | sur CentOS 7 : paquet `js` |
| `curl` et `wgrib2` | téléchargement et découpage des données GFS | `wgrib2` est indispensable pour les dates de plus de 8 jours |
| Slurm | modèle, post-traitement et Zarr sous forme de jobs | les scripts de lancement l'utilisent toujours |

Pour gfortran, le paquet a les options prêtes (`config/make.inc.gfortran`, gfortran 10 ou plus récent), mais
cela n'a pas été testé.

## 2. ecCodes et données

Ces éléments ne sont pas dans le paquet. Ils peuvent se trouver n'importe où : les chemins s'écrivent à
l'étape 3.

**ecCodes** (testé : 2.31.0), compilé avec le même compilateur Fortran que MOLOCH. Il faut cmake 3.12 ou
plus récent et les compilateurs C et C++. Les options utilisées pour l'installation de test, avec les
compilateurs Intel :

```
mkdir eccodes-build && cd eccodes-build
CC=icc CXX=icpc FC=ifort cmake ../eccodes-2.31.0-Source \
  -DCMAKE_INSTALL_PREFIX=/chemin/de/eccodes -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_C_FLAGS="-O2 -fPIC" -DCMAKE_CXX_FLAGS="-O2 -fPIC" -DCMAKE_Fortran_FLAGS="-O2 -fPIC" \
  -DENABLE_FORTRAN=ON -DBUILD_SHARED_LIBS=OFF -DENABLE_MEMFS=OFF -DENABLE_NETCDF=OFF \
  -DENABLE_JPG=OFF -DENABLE_PNG=OFF -DENABLE_AEC=OFF -DENABLE_PYTHON=OFF -DENABLE_EXAMPLES=OFF
make -j 8 && make install
```

Après l'installation, le répertoire d'ecCodes ne doit pas être déplacé : la bibliothèque retient où se
trouvent ses définitions et ses fichiers modèles. L'option `-DCMAKE_INSTALL_LIBDIR=lib` est nécessaire
parce que le Makefile de moloch360 cherche les bibliothèques dans `ECCODES/lib` (sur certains systèmes,
ecCodes les mettrait dans `lib64`).

**Données statiques globales** pour premoloch, environ 46 Go, toutes dans le même répertoire (lien à
définir) :

```
orogr_global_latlon_1km.bin            soil_fao_global_latlon_8km.bin     worldexp.dat
veget_global_latlon_1km.bin            vegtype_GLC2000_global_latlon_1km.bin
ecmwf_glob_0_25_lsm.bin                ecmwf_ifs_1979_2014_t2_clim.bin
lai_global_latlon_1km_day*.bin         fveg_global_latlon_1km_day*.bin
```

**Climatologies pour ecRad**, environ 1,1 Go, depuis https://www.isac.cnr.it/dinamica/geo_dataset/ :

```
ecrad_aerosol_cams_3d_climatology_47r1.txt
ecrad_greenhouse_gas_climatology_46r1.txt
```

Les autres fichiers d'ecRad sont déjà dans le paquet.

**Données initiales** : un répertoire vide où l'on peut écrire suffit. Les GFS sont téléchargés à
l'étape 7.

## 3. Paquet et configuration

```
git clone <adresse> moloch360
cd moloch360
./configure.sh        # ou : python3 configure.py
```

Le lanceur demande les valeurs une par une et propose celles qu'il trouve sur le système (compilateur,
modules chargés, ecCodes) ; les répertoires des données sont à indiquer par celui qui installe. Entrée
accepte la proposition, `-` laisse une valeur vide. Il avertit quand quelque chose ne va pas (ecCodes
compilé avec un autre compilateur, un répertoire qui n'existe pas, un fichier manquant) mais laisse
continuer, pour que la configuration puisse être complétée plus tard. À la fin il écrit
`config/moloch360.conf`, le seul fichier où l'on indique les répertoires : le Makefile et tous les scripts
le lisent. Pour changer une valeur, relancer le lanceur ou modifier le fichier.

| Clé | Quoi écrire |
|---|---|
| `COMPILER` | `ifort` ou `gfortran` |
| `ENV_SETUP` | commandes qui préparent le compilateur et MPI, par exemple `"module load ..."` ; vide s'ils sont déjà dans le PATH |
| `ECCODES` | répertoire d'ecCodes (celui qui contient `bin`, `include`, `lib`, `share`) |
| `STATIC_DATA` | répertoire des données statiques |
| `ECRAD_CLIM` | répertoire des deux climatologies d'ecRad ; vide si elles sont avec les données statiques |
| `INIT_DATA` | répertoire des données initiales ; les GFS iront dans `INIT_DATA/GFS/YYYYMMDDHH` |
| `DOMAIN_DIR`, `RUN_DIR`, `ZARR_WWW`, `BUILD_DIR` | domaines, simulations, répertoire du visualiseur, compilations ; laissés vides, ils sont dans le paquet (`domain/`, `run/`, `zarr_viewer/www`, `build/`) |

Règles d'écriture : `CLÉ=valeur` sans espaces autour de `=`, pas de commentaire sur la même ligne,
guillemets doubles si la valeur contient des espaces, chemins sans espaces.

Les simulations occupent beaucoup de place tant que les fichiers du modèle ne sont pas supprimés : il vaut
mieux mettre `RUN_DIR` sur un disque de grande capacité. Sur les clusters, `M360`, `DOMAIN_DIR`, `RUN_DIR`
et `ZARR_WWW` doivent aussi être visibles depuis les nœuds de calcul.

Vérification :

```
source script/m360_env.sh
which $COMPILER mpif90 grib_ls       # les trois doivent répondre
```

## 4. Compilation

```
make ecrad          # bibliothèque de rayonnement, dans build/ecrad     (environ 2 minutes)
make tools          # premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
ls build/bin        # les quatre exécutables
```

`make` charge lui-même l'environnement du compilateur (`ENV_SETUP` de la configuration) : il n'est pas
nécessaire de le charger d'abord dans le shell. `source script/m360_env.sh` ne sert que pour travailler à
la main, par exemple pour appeler directement `ifort` ou les commandes d'ecCodes.

Ces programmes ne dépendent pas de la grille et n'ont plus à être recompilés. Le modèle, si : sa grille et
son nombre de processus MPI sont fixés à la compilation, et l'étape 6 le compile pour chaque domaine.

Tout ce qui est compilé se trouve dans `build/` ; les sources dans `src/` ne sont pas modifiées.
`make clean` supprime les objets et les exécutables de MOLOCH, pas ecRad.

## 5. Visualiseur (facultatif)

Il sert à regarder les prévisions dans le navigateur et à utiliser l'assistant de domaines depuis la page
web.

```
cd zarr_viewer
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh                  # frontières, fleuves, villes : environ 100 Mo, une seule fois
./serve.sh                    # port 8765, uniquement sur la machine elle-même
```

`requirements.txt` contient les versions pour Python 3.6 ; avec un Python plus récent, il faut numpy,
xarray, zarr version 2, numcodecs, netCDF4.

Depuis un autre ordinateur, on atteint le serveur par un tunnel ssh, à laisser ouvert :

```
ssh -L 8765:localhost:8765 UTILISATEUR@MACHINE
```

puis dans le navigateur `http://localhost:8765/` (visualiseur) ou `http://localhost:8765/wizard/`
(assistant). Plus de détails dans `zarr_viewer/README.md`.

Sans cette étape, les prévisions se font quand même : l'archive Zarr est assemblée avec le Python du
système. Il manque seulement `layers.json`, le fichier des couches géographiques dessinées par le
visualiseur.

## 6. Créer un domaine

En ligne de commande :

```
script/make_domain.sh NOM clé=valeur ...
```

Exemple, un domaine de 646 x 458 points à 4 km centré sur le Sahel, 168 processus sur 6 nœuds de 28 cœurs :

```
script/make_domain.sh sahel_4km clon=4.9 clat=16.1 dlat=0.036 nlon=646 nlat=458 nlev=60 \
    nodes=6 cpn=28 tasks=168 partition=NOM_DE_PARTITION
```

Clés principales : `clon`, `clat` (centre), `dlat` (pas en degrés), `nlon`, `nlat`, `nlev` (points et
niveaux), `rotated` (0 ou 1), `nodes`, `cpn` (cœurs par nœud), `tasks` (processus MPI), `partition`
(partition Slurm). La liste complète est en tête de `make_domain.sh`. Les points demandés sont ajustés pour
que la grille se divise exactement entre les processus.

Ou bien depuis la page de l'assistant (étape 5), qui montre le domaine sur la carte et a un bouton qui
lance le même script.

Résultat dans `DOMAIN_DIR/NOM` :

| Répertoire | Contenu |
|---|---|
| `config/` | `moloch360.inp` (grille, processus, paramètres de premoloch et du modèle) et `postmoloch.inp` |
| `bin/` | le modèle compilé pour ce domaine, premoloch, postmoloch, convert_shf_to_grib2 |
| `scripts/` | `main.sh`, `campaign.sh`, `get_gfs.sh` et les jobs Slurm |
| `log/` | journaux de la compilation et des simulations |

Avant de lancer, vérifier dans `config/` :

- dans `moloch360.inp`, groupe `&model` : pas de temps, schéma de convection, fréquence des sorties. La
  grille et les processus ne se changent pas à la main : on refait le domaine, ce qui conserve le groupe
  `&model` ;
- dans `postmoloch.inp` : les champs à produire et les deux formats de sortie, `OUTPUT_FORMAT_GRIB2` et
  `OUTPUT_FORMAT_ZARR`.

## 7. Lancer une prévision

```
DOMAIN_DIR/NOM/scripts/main.sh YYYYMMDDHH HEURES
```

Exemple : `main.sh 2026112500 48` fait une prévision de 48 heures à partir de l'analyse GFS du
25 novembre 2026 à 00 UTC. Le script :

1. télécharge les GFS et les découpe sur le domaine, dans `INIT_DATA/GFS/YYYYMMDDHH` ;
2. exécute premoloch sur la machine d'où il est lancé ;
3. met en file d'attente trois jobs Slurm enchaînés : modèle, post-traitement, archive Zarr.

Puis il se termine. La simulation est dans `RUN_DIR/NOM_YYYYMMDDHH`, les journaux dans
`DOMAIN_DIR/NOM/log/NOM_YYYYMMDDHH/`. La file d'attente se consulte avec `squeue -u $USER`.

Variantes utiles (variables à écrire devant la commande) :

| Variable | Effet |
|---|---|
| `STEPS="post zarr"` | refait seulement les étapes indiquées (parmi `gfs pre model post zarr`) |
| `GFS_DIR=répertoire` | utilise des fichiers GFS déjà présents, sans télécharger |
| `ZARR_OUT=répertoire` | écrit l'archive Zarr dans un autre répertoire du visualiseur |

Pour une série de simulations, une par jour sur une période :
`scripts/campaign.sh DÉBUT FIN "nom:nconvtype"` ; les instructions sont en tête du script.

## 8. Résultats

| Quoi | Où |
|---|---|
| Fichiers GRIB2, un par échéance | `RUN_DIR/NOM_YYYYMMDDHH/post/grib2/` |
| Archive Zarr | `ZARR_WWW/data/moloch_YYYYMMDDHH_NOM.zarr` |
| Liste des simulations du visualiseur | `ZARR_WWW/stores.json` |

Dans le visualiseur, la simulation apparaît dans le menu après avoir rechargé la page.

## Mettre à jour le paquet

```
git pull
source script/m360_env.sh
make tools
```

Si les sources du modèle ont changé, refaire les domaines avec
`FORCE=1 script/make_domain.sh NOM ...` (recompile même si l'exécutable existe déjà).
`moloch360.conf`, `build/`, `domain/` et `run/` ne sont pas dans git et ne sont pas modifiés.

## Problèmes fréquents

| Message ou symptôme | Cause et remède |
|---|---|
| `config/moloch360.conf non trovato` | l'étape 3 manque : lancer `./configure.sh` ou `python3 configure.py` |
| `ecRad non compilato in ...` | exécuter `make ecrad` |
| erreurs sur `eccodes.mod` ou `-leccodes` à la compilation | `ECCODES` erroné, ou ecCodes compilé avec un autre compilateur |
| `(NLON-2) non e multiplo di NPROCSX` | grille et processus écrits à la main dans `moloch360.inp` : refaire le domaine avec `make_domain.sh` |
| `check values of nprocsx and nprocsy` dans le journal du modèle | le job demande un nombre de processus différent de celui de l'exécutable : refaire le domaine avec le bon `tasks` |
| `... not found in ... (ECRAD_CLIM in moloch360.conf)` | les deux climatologies d'ecRad manquent |
| `Not found the sample of GRIB file` | le répertoire d'ecCodes a été déplacé après l'installation : le réinstaller, ou indiquer les fichiers modèles avec la variable `ECCODES_SAMPLES_PATH` |
| premoloch attend sur `Input file grib_001 not available` | les fichiers GFS de la simulation manquent dans `INIT_DATA/GFS/YYYYMMDDHH` |
| `griglia non gestita (rotated_ll)` à l'assemblage de l'archive Zarr | l'archive Zarr demande une grille non tournée ; les GRIB2 sont écrits quand même |
| page du visualiseur vide | le tunnel ssh est fermé, ou le serveur n'est pas démarré |

Les messages des scripts sont en italien : ils sont cités ici tels qu'ils apparaissent.

## Ce qui a été testé

Avec ifort 19.0.3, OpenMPI 4.0.3 et ecCodes 2.31.0 sur CentOS 7 : compilation d'ecRad, des outils et du
modèle ; création d'un domaine ; `main.sh` jusqu'au prétraitement ; modèle, post-traitement et assemblage
de l'archive Zarr lancés à la main, avec des résultats égaux à ceux de l'installation précédente. Pas
encore testés dans ce paquet : les trois jobs Slurm enchaînés, la campagne, le bouton de l'assistant et la
compilation avec gfortran.
