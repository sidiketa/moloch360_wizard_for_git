# moloch360

Autres langues : [English](README.md) · [italiano](README_it.md)

Paquet pour compiler et utiliser le modèle météorologique MOLOCH (CNR-ISAC), extrait de la distribution
`globo-bolam-moloch`, version 26.2 (avril 2026). Il ne contient que ce dont MOLOCH a besoin : les sources
de BOLAM, de GLOBO et du graphique `plgribfa` n'y sont pas.

État : ébauche. La compilation, la création d'un domaine, le prétraitement, le modèle, le post-traitement
et l'archive Zarr ont été testés avec ifort 19, lancés à la main ; les jobs Slurm enchaînés, la campagne et
la page de l'assistant n'ont pas encore été testés dans le paquet.

Pour installer : [doc/INSTALLATION_fr.md](doc/INSTALLATION_fr.md).

## Contenu

```
INSTALL_fr.md            guide rapide d'installation (aussi INSTALL.md, INSTALL_it.md)
wizard.sh                assistant web à quatre onglets : installation, domaines, prévisions, visualiseur (doc/WIZARD_fr.md)
install.sh, install.py   installation guidée, la première chose à lancer : configuration, compilation
                         d'ecRad et des programmes, création d'un domaine de test
configure.sh, configure.py  la configuration guidée seule : ils écrivent config/moloch360.conf
Makefile                 compilation d'ecRad, des outils et du modèle
src/moloch/              modèle, premoloch, postmoloch (sources ISAC avec les modifications listées plus bas)
src/common/              routines communes utilisées par MOLOCH (sol, lecture et écriture GRIB2, météogrammes)
src/ecrad_1p6p1_isac/    ecRad 1.6.1, version ISAC, avec les fichiers des paramètres de rayonnement
script/                  tous les scripts : m360_env.sh (environnement commun), make_domain.sh (crée un
                         domaine) avec les modèles des scripts d'un domaine, gen_dimensions.sh,
                         scripts de lancement de premoloch, du modèle et du post-traitement
config/                  exemples de moloch360.inp et postmoloch.inp ; options des compilateurs (make.inc.*) ;
                         moloch360.conf.example ; textes de la configuration guidée
domain_wizard/           assistant de domaines : page web et sa partie serveur (le bouton appelle script/make_domain.sh)
zarr_viewer/             visualiseur Zarr : pages web, serveur, convertisseurs GRIB2 et TAMSAT
doc/                     guide d'installation (italien, français, anglais) ;
                         modifiche_sorgenti_isac.diff : différences par rapport aux sources ISAC 26.2
------------------------ hors de git :
config/moloch360.conf    la configuration de l'utilisateur (écrite par configure.sh ou configure.py)
build/                   tout ce qui est compilé : ecrad/ (bibliothèque), bin/ (exécutables), objets
domain/NOM/              un domaine : config/ (fichiers d'entrée), bin/ (exécutables copiés de build/bin),
                         scripts/ (lancement), log/
run/                     simulations
```

Ne sont pas dans le paquet et doivent être obtenus séparément :

| Quoi | Où |
|---|---|
| MPI (testé : OpenMPI 4.0.3) | lien à définir |
| ecCodes (testé : 2.31.0), compilé avec le même compilateur Fortran | lien à définir |
| zlib (`libz`), en général déjà dans le système | paquet du système |
| Données statiques globales pour premoloch (orographie, sol, végétation ; environ 46 Go) | lien à définir |
| Climatologies d'aérosols et de gaz à effet de serre pour ecRad (environ 1,1 Go) | https://www.isac.cnr.it/dinamica/geo_dataset/ (voir `src/ecrad_1p6p1_isac/README.txt`) |
| Environnement Python du visualiseur (`zarr_viewer/venv`) et ses données géographiques | voir `zarr_viewer/README_fr.md` |

## Assistant web

```
./wizard.sh
```

Les mêmes étapes peuvent se faire dans le navigateur : une page à quatre onglets pour la configuration et
la compilation, les domaines, les prévisions et le visualiseur. Voir [doc/WIZARD_fr.md](doc/WIZARD_fr.md).

## Installation guidée

```
./install.sh          # ou : python3 install.py
```

C'est le chemin le plus rapide du paquet tel qu'il est téléchargé à un modèle prêt à tourner. Elle fait
quatre étapes et saute celles déjà faites : la configuration guidée décrite ci-dessous, `make ecrad`,
`make tools` et la création d'un domaine de test (4 km sur le Sahel), qui compile aussi le modèle. Pour le
domaine elle montre les partitions Slurm trouvées et propose nœuds et cœurs ; le domaine peut être créé tel
que proposé, modifié valeur par valeur, ou sauté. Après une erreur, corriger et relancer. Options :
`--lang en|fr|it`, `--yes` (aucune question), `--no-domain`. Les sections suivantes décrivent les mêmes
étapes faites à la main.

## Configuration générale

```
./configure.sh        # ou : python3 configure.py
```

La configuration guidée est la première chose à lancer. Elle cherche sur le système les compilateurs, MPI,
ecCodes et les autres programmes et propose ce qu'elle trouve ; les répertoires des données sont demandés
sans proposition. À la fin elle écrit `config/moloch360.conf`. Les deux lanceurs font la même chose :
`configure.sh` n'a besoin que de bash 4, `configure.py` de Python 3. Options : `--lang en|fr|it`, `--yes`
(aucune question), `--set CLÉ=VALEUR`. On peut la relancer à tout moment : les valeurs actuelles sont
proposées et l'ancien fichier est gardé sous le nom `config/moloch360.conf.old`. Sans lanceur : copier
`config/moloch360.conf.example` dans `config/moloch360.conf` et le modifier.

`config/moloch360.conf` est le seul endroit où l'on écrit les répertoires : ecCodes, données statiques,
climatologies d'ecRad, données initiales, domaines, simulations, répertoire du visualiseur, compilations.
Il est lu par le Makefile et, à travers `script/m360_env.sh`, par tous les scripts, y compris ceux générés
pour chaque domaine : ceux-ci le relisent à chaque lancement, donc si un répertoire change, il n'est pas
nécessaire de les régénérer. Il contient aussi le compilateur (`COMPILER`) et les commandes qui préparent
son environnement (`ENV_SETUP`, par exemple `module load ...`).

Pour travailler à la main dans le shell : `source script/m360_env.sh`.

## Compilation

```
source script/m360_env.sh
make ecrad        # une seule fois : bibliothèque dans build/ecrad (environ 2 minutes)
make tools        # une seule fois : premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
```

Ces programmes ne dépendent pas de la grille : premoloch la lit dans `moloch360.inp` au démarrage,
postmoloch dans les fichiers du modèle. Seul le modèle a sa grille et son nombre de processus MPI fixés à
la compilation (`dimensions.inc`), et doit être compilé pour chaque domaine : `make_domain.sh` s'en charge.

## Créer un domaine

```
script/make_domain.sh NOM clé=valeur ...      # ou le bouton de l'assistant
```

Il écrit `domain/NOM/config/moloch360.inp` et `postmoloch.inp`, génère `dimensions.inc`, compile le modèle
dans `build/` (`make model INP=...`), copie le modèle et les outils dans `domain/NOM/bin`, et écrit les
scripts de lancement (`main.sh`, `campaign.sh`, les jobs Slurm) dans `domain/NOM/scripts`. Il faut le
refaire quand la grille ou le nombre de processus change.

## Fichiers d'entrée

Par rapport à la distribution ISAC, il y a deux fichiers au lieu de cinq.

**`moloch360.inp`** remplace `premoloch.inp`, `moloch.inp` et `dimensions.inc`. Il contient trois groupes :

| Groupe | Lu par | Contenu |
|---|---|---|
| `&PARAM_DIMENSIONS` | `script/gen_dimensions.sh` | NPROCSX, NPROCSY : processus MPI dans les deux directions |
| `&PARAM_PREMOLOCH` | premoloch | grille, niveaux de sol, données d'entrée (comme `premoloch.inp`) |
| `&MODEL` | moloch | paramètres de la simulation (comme `moloch.inp`) |

`dimensions.inc` ne s'écrit plus à la main : `make model` le génère à partir de `moloch360.inp`. La grille
s'écrit donc une seule fois. Le script vérifie que (NLON-2) est un multiple de NPROCSX et (NLAT-2) de
NPROCSY.

**`postmoloch.inp`** reste séparé ; postmoloch et convert_shf_to_grib2 le lisent dans le répertoire de
travail, où premoloch et moloch cherchent `moloch360.inp`. Par rapport à la distribution ISAC :

- `grib_sample.inp` n'est plus nécessaire. Le fichier modèle GRIB2 est celui de l'installation d'ecCodes,
  que postmoloch demande par son nom (`regular_ll_sfc_grib2`) : ecCodes sait où se trouvent ses fichiers
  modèles, il n'y a donc aucun chemin à écrire. Pour utiliser un autre répertoire de fichiers modèles, il y
  a la variable d'environnement `ECCODES_SAMPLES_PATH` d'ecCodes.
- `OUTPUT_FORMAT_ZARR = .T.` fait écrire à postmoloch les champs aussi pour une archive Zarr (voir plus
  bas).

## Sortie directe en Zarr

Avec `OUTPUT_FORMAT_ZARR = .T.` dans `&POSTP`, postmoloch écrit chaque champ de la grille horizontale aussi
sous forme de bloc Zarr déjà compressé, dans le répertoire `zarr_parts/` du post-traitement : un
sous-répertoire par échéance, avec les blocs et un index. Les noms, les unités et les niveaux sont ceux
qu'ecCodes donne au message GRIB2 du même champ ; les variables portent donc les mêmes noms que dans les
archives faites par `grib2zarr.py`.

Chaque échéance est post-traitée par un processus différent, l'archive se termine donc à la fin :
`zarr_viewer/parts2zarr.py RÉPERTOIRE_PARTIES [RÉPERTOIRE_WWW] [ÉTIQUETTE]` relie les blocs, écrit les
métadonnées (dimensions, intervalles des valeurs, `.zmetadata`), calcule la pluie cumulée et met à jour
`stores.json`. Il lui faut quelques secondes et seulement Python 3 : ni ecCodes ni l'environnement Python
du visualiseur. `zarr_job.sh` l'utilise de lui-même quand il trouve `zarr_parts/` ; sinon il convertit les
GRIB2 comme avant.

`OUTPUT_FORMAT_GRIB2` et `OUTPUT_FORMAT_ZARR` sont indépendants : on peut garder l'un des deux ou les deux.
Les valeurs de l'archive Zarr directe sont celles à 32 bits du post-traitement, sans l'arrondi à 16 bits
des GRIB2 ; c'est pourquoi les blocs occupent environ une fois et demie la place des GRIB2. Les coupes
verticales et les champs statiques restent uniquement en GRIB2. Comme pour `grib2zarr.py`, il faut une
grille non tournée.

## Assistant et visualiseur

`zarr_viewer/serve.sh` démarre le serveur ; `zarr_viewer/www/wizard` est un lien vers `domain_wizard/www`,
le même serveur sert donc aussi l'assistant. Les répertoires que l'assistant propose sont ceux de
`moloch360.conf`. La page de l'assistant montre encore l'aperçu des fichiers avec les noms de la
distribution ISAC (`premoloch.inp`, `dimensions.inc`) : ce qui compte est ce qu'écrit `make_domain.sh`. Les
détails sont dans `domain_wizard/README_fr.md` et `zarr_viewer/README_fr.md`.

## Modifications des sources ISAC

Quelques points, tous marqués dans le code par le commentaire `moloch360` ; le détail est dans
`doc/modifiche_sorgenti_isac.diff`.

| Fichier | Modification |
|---|---|
| `src/moloch/premoloch.F90` | lit `&PARAM_PREMOLOCH` dans `moloch360.inp` |
| `src/moloch/moloch.F90` | lit `&MODEL` dans `moloch360.inp` |
| `src/moloch/postmoloch.F90` | nouvelle option `OUTPUT_FORMAT_ZARR` dans `&POSTP` |
| `src/common/write_grib2_data.F90` | fichier modèle GRIB2 demandé à ecCodes par son nom, sans `grib_sample.inp` ; écriture des parties Zarr |
| `src/common/convert_shf_to_grib2.F90` | ne lit plus `grib_sample.inp` |
| `src/common/write_zarr_part.F90` | nouveau fichier : blocs Zarr compressés avec zlib et index de chaque échéance |

Fichiers de la distribution ISAC laissés de côté : `moloch_shf_w.F90` (variante qu'aucun Makefile ne
compile), `radiat_param.F90` (utile seulement sans ecRad ; ici le modèle est toujours compilé avec ecRad),
`def_soil_old_antarctic.F90`, les programmes de filtrage GRIB2 et tout ce qui concerne BOLAM et GLOBO.

## Licences

Les sources de MOLOCH sont distribuées par le CNR-ISAC sous licence GNU AGPL version 3 (fichier
`LICENSE`) ; ce paquet, qui les contient et les modifie, est distribué sous la même licence. ecRad a ses
propres licences, dans `src/ecrad_1p6p1_isac/` (`LICENSE`, `NOTICE`, `COPYING`).
