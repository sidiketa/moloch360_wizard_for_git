# moloch360 – installation

Autres langues : [English](INSTALL.md) · [italiano](INSTALL_it.md)

Cette page conduit du paquet tel qu'il est téléchargé à une première prévision. Après les prérequis il y a
**deux parcours qui font les mêmes choses** : on en choisit un.

| | Parcours | Pour qui |
|---|---|---|
| **0** | [Prérequis](#0-prérequis) | tous |
| **1** | [Avec l'assistant](#1-parcours-avec-lassistant), dans le navigateur | ceux qui préfèrent une page avec les vérifications sous les yeux |
| **2** | [Depuis le terminal](#2-parcours-depuis-le-terminal-bash-ou-python), avec bash ou Python | ceux qui travaillent sans navigateur, ou veulent une installation automatique |

Les deux parcours écrivent les mêmes fichiers (`config/moloch360.conf`, `build/`, `domain/`) : on peut
commencer avec l'un et continuer avec l'autre. Le guide avec chaque étape faite à la main est
[doc/INSTALLATION_fr.md](doc/INSTALLATION_fr.md) ; celui de l'assistant est [doc/WIZARD_fr.md](doc/WIZARD_fr.md).

---

## 0. Prérequis

**Déjà présents sur la machine :**

| Quoi | Notes |
|---|---|
| Compilateur Fortran avec MPI | testé : ifort 19.0.3 avec OpenMPI 4.0.3 ; gfortran 10 ou plus récent a ses options prêtes mais n'est pas testé |
| GNU make, bash 4, awk, zlib | normalement déjà dans le système |
| Python 3.6 ou plus récent | assistant, archives Zarr, `install.py` ; pas nécessaire à `install.sh` |
| `js` (shell SpiderMonkey) | nécessaire pour créer un domaine ; sur CentOS 7 c'est le paquet `js` |
| `curl` et `wgrib2` | téléchargement et découpe des données GFS |
| Slurm | le modèle, le post-traitement et le Zarr tournent comme jobs |

**À se procurer**, parce qu'ils ne sont pas dans le paquet. Ils peuvent être n'importe où : les répertoires
sont indiqués pendant l'installation.

| Quoi | Taille | Notes |
|---|---|---|
| ecCodes avec l'interface Fortran | – | compilé avec le même compilateur Fortran ; testé : 2.31.0. Comment le compiler : [doc/INSTALLATION_fr.md](doc/INSTALLATION_fr.md), étape 2 |
| Données statiques globales pour premoloch | environ 46 Go | orographie, sol, végétation ; un seul répertoire |
| Climatologies d'ecRad | environ 1,1 Go | deux fichiers, depuis https://www.isac.cnr.it/dinamica/geo_dataset/ |
| Un répertoire pour les données initiales | vide | il faut pouvoir y écrire ; les GFS y sont téléchargés |

**Le paquet :**

```
git clone <adresse> moloch360
cd moloch360
```

---

## 1. Parcours avec l'assistant

```
./wizard.sh
```

Le script affiche l'adresse à ouvrir dans le navigateur, qui finit par `?key=...`, et la commande ssh à
utiliser quand le navigateur est sur un autre ordinateur. Il n'a besoin que de Python 3. La clé change à
chaque démarrage : sans elle on peut lire les pages mais rien enregistrer ni lancer.

On suit les onglets dans l'ordre :

| Onglet | Que faire | Durée |
|---|---|---|
| **1. Répertoires et outils** | compléter les valeurs : le compilateur et l'environnement sont proposés, les répertoires des données sont à écrire. Cliquer sur « Vérifier et enregistrer » jusqu'à ce que chaque ligne soit OK, puis sur « Compiler ecRad et les programmes » | environ 4 minutes |
| **2. Domaine** | garder le domaine de test `sahel_4km` ou le modifier ; choisir les nœuds, les cœurs et la partition de son cluster ; vérifier les options physiques. Cliquer sur « Créer le domaine » sous la carte, puis sur « Compiler » dans le cadre « Compiler le modèle » | environ 1 minute |
| **3. Prévision** | choisir le domaine, la date et l'heure de l'analyse GFS, la durée et les formats de sortie (GRIB2, Zarr) ; cliquer sur « Lancer la prévision ». La page montre l'état des trois jobs | selon le domaine |
| **4. Visualiseur** | regarder le résultat | – |

Le serveur s'arrête avec Ctrl-C ; on peut le relancer à tout moment, ce qui est fait reste.

---

## 2. Parcours depuis le terminal (bash ou Python)

```
./install.sh              # ou : python3 install.py
```

Les deux scripts font la même chose : `install.sh` n'a besoin que de bash 4, `install.py` de Python 3. Ils
posent leurs questions en anglais, en français ou en italien (`--lang en|fr|it` ; par défaut la langue du
système), en quatre étapes, en sautant celles déjà faites :

| Étape | Ce qui se passe | Durée |
|---|---|---|
| 1. Configuration | il cherche les compilateurs, MPI, ecCodes et les autres programmes et propose ce qu'il trouve ; il demande les répertoires des données ; il écrit `config/moloch360.conf` | quelques minutes |
| 2. ecRad | `make ecrad` | environ 2 minutes |
| 3. Programmes | `make tools` : premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram | environ 1 minute et demie |
| 4. Domaine de test | il propose `sahel_4km` (646 × 458 × 60 points, 4 km sur le Niger et le Burkina Faso) avec les nœuds et les cœurs de la partition Slurm trouvée ; on le crée tel quel, on change les valeurs, ou on le saute. Le modèle est compilé ici aussi | environ 1 minute |

Comment répondre : Entrée accepte la proposition affichée entre `[crochets]` ; taper une autre valeur pour
la changer ; taper `-` pour laisser une valeur vide. Si une compilation échoue, le script montre les
dernières lignes du journal et la cause la plus probable : corriger `config/moloch360.conf` (ou lancer
`./configure.sh`) et relancer `./install.sh`.

Puis la première prévision, de 6 heures :

```
domain/sahel_4km/scripts/main.sh YYYYMMDDHH 6
```

avec la date et l'heure d'une analyse GFS des derniers jours, par exemple `2026120100`. Le script télécharge
les GFS, exécute premoloch et met en file trois jobs Slurm (modèle, post-traitement, Zarr), que l'on suit
avec `squeue -u $USER`.

Sans questions, pour une installation automatique : `./install.sh --yes` après avoir écrit à la main
`config/moloch360.conf` (en copiant `config/moloch360.conf.example`).

---

## Ce que l'on a à la fin (dans les deux parcours)

| Où | Quoi |
|---|---|
| `config/moloch360.conf` | sa propre configuration ; le seul fichier avec les répertoires |
| `build/bin/` | les programmes et le modèle |
| `domain/sahel_4km/` | le domaine : `config/` (fichiers d'entrée), `bin/` (exécutables), `scripts/` (lancement), `log/` (journaux) |
| `run/sahel_4km_YYYYMMDDHH/` | la prévision |
| `zarr_viewer/www/data/` | les archives Zarr montrées par le visualiseur |

`build/`, `domain/`, `run/` et `config/moloch360.conf` ne sont pas dans git.

Avant une vraie prévision, vérifier les options physiques du domaine (onglet « Domaine », ou le groupe
`&model` de `domain/sahel_4km/config/moloch360.inp`) : pas de temps, schéma de convection.

## Facultatif : environnement Python du visualiseur

Il sert à convertir des GRIB2 à la main et pour les couches géographiques détaillées (routes, limites
administratives internes). Sans lui le visualiseur fonctionne quand même, avec la carte du monde de
l'assistant.

```
cd zarr_viewer
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh
```

## Quand quelque chose ne va pas

| Message ou symptôme | Cause et remède |
|---|---|
| `config/moloch360.conf non trovato` | la configuration manque : onglet 1 de l'assistant, ou `./install.sh` |
| `ifort: command not found`, `mpif90: command not found` | `ENV_SETUP` de la configuration ne charge pas le compilateur et MPI |
| erreurs sur `eccodes.mod` ou `-leccodes` | `ECCODES` est faux, ou ecCodes a été compilé avec un autre compilateur |
| `js: command not found` à la création d'un domaine | le shell SpiderMonkey manque ; un autre nom se donne avec `JS_SHELL=nom` |
| l'assistant ne peut ni enregistrer ni lancer | l'adresse est sans clé : ouvrir celle affichée par `wizard.sh` |
| un domaine ne peut pas être choisi dans l'onglet « Prévision » | il n'est pas encore compilé : onglet « Domaine », cadre « Compiler le modèle » |
| le job du modèle s'arrête tout de suite | le job demande un nombre de processus différent de celui de l'exécutable : recréer le domaine |

La liste complète est à la fin de [doc/INSTALLATION_fr.md](doc/INSTALLATION_fr.md).
