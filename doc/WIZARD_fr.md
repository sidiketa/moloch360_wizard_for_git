# moloch360 – l'assistant

Autres langues : [English](WIZARD.md) · [italiano](WIZARD_it.md)

L'assistant est une page web à quatre onglets qui couvre l'installation, les domaines, les prévisions et les
résultats. Il fait les mêmes choses que `install.sh`, `script/make_domain.sh` et le `main.sh` d'un domaine,
qui restent disponibles dans le terminal.

## Démarrage

```
./wizard.sh              # port 8770 ; un autre port : ./wizard.sh 8780
```

Le script affiche l'adresse à ouvrir, par exemple `http://localhost:8770/wizard/?key=3f9c…`, et la commande
ssh à utiliser depuis un autre ordinateur. Il n'a besoin que de Python 3 ; rien n'est à installer avant.

L'assistant est prévu pour la personne qui installe le paquet. Le serveur ne répond que sur la machine
elle-même (127.0.0.1), et l'adresse finit par une clé créée à chaque démarrage : sans la clé on peut lire les
pages mais rien enregistrer, compiler ou lancer, de sorte que les autres utilisateurs de la même machine ne
peuvent pas utiliser votre assistant. Tout ce que l'assistant lance tourne avec votre utilisateur. Le
serveur s'arrête avec Ctrl-C.

## Les quatre onglets

| Onglet | Ce qu'il fait |
|---|---|
| 1. Répertoires et outils | montre le compilateur, l'environnement, ecCodes et les répertoires des données et de travail, chacun avec le résultat de sa vérification (OK, attention, erreur et la raison) ; les valeurs peuvent être changées et sont enregistrées dans `config/moloch360.conf`. Deux boutons compilent ecRad et les programmes et affichent OK quand c'est fait |
| 2. Domaine | l'assistant de domaines : il part du domaine de test `sahel_4km` ; on peut charger un domaine existant de `domain/` ; le cadre des options physiques contient les valeurs du groupe `&model` qui ne concernent pas une prévision en particulier ; sous la carte, « Créer le domaine » écrit ses fichiers ; dans le cadre « Compiler le modèle » on choisit un domaine et on compile son modèle |
| 3. Prévision | une prévision sur un domaine : source des données d'entrée (GFS téléchargé automatiquement, ou fichiers déjà dans un répertoire), date et heure, durée et les autres valeurs de `&model` propres à une prévision, formats de sortie (GRIB2, Zarr), puis le lancement et l'état des jobs Slurm |
| 4. Visualiseur | le visualiseur des prévisions |

Notes :

- **Onglet 1.** Sans configuration, la page propose ce qu'elle trouve sur le système ; les répertoires des
  données sont à indiquer. Le compilateur et MPI sont vérifiés en exécutant réellement `ENV_SETUP`.
- **Onglet 2.** Les valeurs laissées hors des options physiques, parce qu'elles se donnent pour chaque
  prévision dans l'onglet 3, sont `hrun`, `hist`, `hist_full_res`, `hbound`, `hdiag`, `mswshf`, `mhfr`,
  `hrst`, `hback`, `hspray`. Les options peuvent aussi être enregistrées dans un domaine existant sans
  recompiler.
- **Onglet 3.** Les valeurs de la prévision et les formats de sortie sont écrits dans la copie des fichiers
  d'entrée de la prévision (`run/NOM_YYYYMMDDHH/config/`) ; les fichiers du domaine ne sont pas modifiés.
  Les champs en sortie sont ceux activés dans `config/postmoloch.inp` du domaine : la page les liste, pour
  les changer il faut modifier ce fichier. Une seule prévision est préparée à la fois ; pour une série de
  prévisions il y a `scripts/campaign.sh` du domaine.
- **Onglet 4.** Pour convertir les GRIB2 et dessiner les couches géographiques le visualiseur a besoin de
  son environnement Python (`zarr_viewer/README_fr.md`) ; sans lui, les prévisions s'affichent sans côtes ni
  frontières.

## Fichiers

| Fichier | Rôle |
|---|---|
| `wizard.sh` | démarre le serveur et affiche l'adresse avec la clé |
| `domain_wizard/www/index.html` | la page avec les quatre onglets |
| `domain_wizard/www/setup.html`, `domain.html`, `run.html` | les pages des onglets 1, 2 et 3 (l'onglet 4 est `zarr_viewer/www/index.html`) |
| `domain_wizard/www/common.js`, `common.css` | fonctions et style communs aux pages |
| `domain_wizard/wizard_api.py` | partie serveur : vérifie chaque requête et lance `make`, `make_domain.sh`, `main.sh` |
| `configure.py` | les vérifications de la configuration, communes avec la configuration guidée du terminal |
