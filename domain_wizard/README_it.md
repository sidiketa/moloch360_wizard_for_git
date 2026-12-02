# Wizard dei domini MOLOCH

> Questa pagina descrive il wizard dei domini com'era prima del wizard a quattro tab. Che cosa è cambiato: la pagina è ora il tab 2 del wizard (`www/domain.html`), avviato con `./wizard.sh`; il riquadro “Cartelle”, `wizard_dirs.json` e `wizard_admin.key` non ci sono più (le cartelle sono quelle del tab 1); al loro posto c'è il riquadro delle opzioni fisiche, e “Caricare un premoloch.inp” è diventato “Dominio esistente”. Vedere [doc/WIZARD_it.md](../doc/WIZARD_it.md).

Altre lingue: [English](README.md) · [français](README_fr.md)

Versione 1.9, come inclusa nel pacchetto moloch360.

Una pagina web per disegnare su una carta il dominio di una corsa di MOLOCH (CNR-ISAC), nello stile del WRF
Domain Wizard, e uno script che crea il dominio: file di ingresso, modello compilato per quella griglia,
script di lancio. Oltre al dominio il wizard prende il numero di nodi e di core, e aggiusta il numero di
punti di griglia secondo la regola di MOLOCH.

## La regola di MOLOCH

In MOLOCH la griglia e la decomposizione MPI sono fissate alla compilazione (`gnlon`, `gnlat`, `nprocsx`,
`nprocsy` di `dimensions.inc`, che moloch360 genera da `moloch360.inp`). Ogni processo lavora su un
sottodominio di `(gnlon − 2) / nprocsx + 2` per `(gnlat − 2) / nprocsy + 2` punti, quindi in ogni direzione
`(N − 2)` deve essere multiplo del numero di processi, e il quoziente `(N − 2) / nprocs` deve essere pari.
Il wizard prende il numero di punti chiesto e lo porta al valore più vicino che rispetta la regola (oppure
al successivo verso l'alto o verso il basso).

## Come si usa

La pagina è servita dal server del visualizzatore: `http://localhost:8765/wizard/` (`zarr_viewer/www/wizard`
è un link a `www/`). La pagina non ha bisogno della rete; il pulsante di compilazione ha bisogno del server
del visualizzatore.

La pagina parte sempre dal dominio `slapis_4km` (646 × 458 × 60 punti, 4 km, 6 nodi × 28 core,
decomposizione 14 × 12).

- **Dominio**: tipo di griglia, centro, larghezza e altezza. Sulla carta: trascinare il dominio per
  spostarlo, trascinare un angolo per ridimensionarlo attorno al suo centro, trascinare la carta per
  spostare la vista, rotella per ingrandire, doppio clic per inquadrare il dominio.
- **Griglia**: la risoluzione si dà come `DLAT` in gradi oppure in km, secondo la scelta fatta con
  "Risoluzione data con". Con `DLAT`, il campo dei km e `DLON` non si possono modificare; con i km, `DLAT` e
  `DLON` non si possono modificare. Gli altri valori sono calcolati (`DLON` da `DLAT` e dalla latitudine del
  centro). Poi punti voluti, livelli.
- **Processori**: nodi, core per nodo, processi MPI ("tutti i core" imposta nodi × core per nodo),
  decomposizione `nprocsx × nprocsy` (automatica, oppure una coppia qualsiasi il cui prodotto sia il numero
  di processi), verso dell'aggiustamento. Un riquadro mostra la proposta, per esempio
  `6 nodes × 28 cores = 168`, decomposizione `14 × 12`, con i due quozienti.
- **Caricare un premoloch.inp**: incollare il blocco `&PARAM_PREMOLOCH` di un file esistente (anche di un
  `moloch360.inp`) per mostrare quel dominio.
- **Risultato**: punti aggiustati, decomposizione, punti per sottodominio, processi per nodo, estensione,
  angoli, nome dell'eseguibile, e un'anteprima dei valori sotto forma di tre file con i nomi della
  distribuzione ISAC (`premoloch.inp`, `dimensions.inc`, `moloch_job.sh`). In moloch360 i primi due sono un
  solo file, `moloch360.inp`, scritto da `make_domain.sh` (vedere sotto): l'anteprima mostra gli stessi
  valori. `SOIL_LEV0` contiene le prime `NLEVG` profondità di suolo della configurazione di riferimento (al
  massimo 13), perché premoloch le conta per ricavare il numero di livelli di suolo.

## Cartelle

Le cartelle vengono da `config/moloch360.conf` del pacchetto:

| Cartella | Chiave di `moloch360.conf` | Variabile per `make_domain.sh` |
|---|---|---|
| Cartella dei domini (dove viene creata `NAME/`) | `DOMAIN_DIR` | `MOLOCH_DOMAIN_DIR` |
| Dati statici letti da premoloch | `STATIC_DATA` | `MOLOCH_GEO_DIR` |
| Dati GFS, una sottocartella `YYYYMMDDHH` per corsa | `INIT_DATA` (sottocartella `GFS`) | `MOLOCH_GFS_DIR` |
| Cartella delle corse (valore predefinito di `main.sh`) | `RUN_DIR` | `MOLOCH_RUNS_DIR` |
| Cartella del visualizzatore in cui vengono scritti gli archivi Zarr | `ZARR_WWW` | `VIEWER_WWW` |

Gli script di un dominio leggono `moloch360.conf` a ogni avvio: quando lì cambia una cartella, non occorre
crearli di nuovo. Le variabili della terza colonna indicano a `make_domain.sh` un'altra cartella per un
solo dominio; questa viene allora scritta così com'è negli script del dominio. I sorgenti del modello sono
sempre quelli del pacchetto.

Il riquadro "Cartelle" della pagina, sopra quello della compilazione, propone le cartelle di
`moloch360.conf`. Per proporne altre, creare `wizard_dirs.json` in questa cartella (un elenco per ruolo,
prima voce = valore predefinito; viene riletto a ogni richiesta), oppure usare il pulsante "Modificare
l'elenco delle cartelle" della pagina: una cartella per riga per ogni ruolo, salvate solo con la chiave di
amministrazione scritta in `wizard_admin.key` (un file leggibile solo dal proprietario dell'installazione;
se manca o è più corto di 8 caratteri, la modifica dalla pagina è disattivata). Nella pagina le cartelle si
scelgono da elenchi, non si scrivono, e il server controlla che ognuna esista. Il motivo è che la pagina
non ha password: chiunque raggiunga la porta del server può avviare una compilazione come l'utente che
esegue il server.

## Compilare il modello per il dominio

Il riquadro "Compilare il modello per questo dominio" prende un nome di dominio (valore predefinito
`slapis_4km`) e crea `NAME` nella cartella dei domini, creandola se necessario:

- `bin/`: l'eseguibile del modello compilato per quella griglia e quella decomposizione, `premoloch`,
  `postmoloch`, `convert_shf_to_grib2`. Sono compilati in `BUILD_DIR` dal Makefile del pacchetto e copiati
  qui;
- `config/`: solo i file di ingresso. `moloch360.inp` contiene la decomposizione MPI
  (`&PARAM_DIMENSIONS`), la griglia (`&PARAM_PREMOLOCH`) e i parametri della corsa (`&MODEL`). I primi due
  gruppi sono scritti dal wizard; il gruppo `&MODEL` è conservato da un file esistente, oppure copiato
  dall'esempio del pacchetto con il `dtstep` indicativo (da controllare). Quando cambia la griglia o la
  decomposizione, il vecchio file è conservato in `log/` come `moloch360.inp.before_DATE`. `postmoloch.inp`
  è copiato dall'esempio del pacchetto se non c'è ancora (da controllare; uno esistente non viene toccato).
  La prima corsa sul dominio lascia qui anche `land_par.bin` e `model_param_constant.bin` (vedere sotto);
- `scripts/`: tutto ciò che serve per lanciare: `main.sh` e `campaign.sh` (vedere sotto), i job Slurm
  `moloch_job.sh`, `postmoloch_job.sh` (postprocessing parallelo, stessa partizione, stessi nodi e processi
  del modello) e `zarr_job.sh` (archivio Zarr per il visualizzatore, su un nodo), `get_gfs.sh` (dati GFS per
  l'area del dominio) e copie di `run_premoloch.sh`, `run_moloch.sh`, `post_instant.sh` da `script/` del
  pacchetto;
- `log/`: `build.log`, `build_tools.log`, `wizard.log`, `build.status`, e i registri delle corse: una
  cartella per corsa (`main.log`, `premoloch.log`, `slurm_model_ID.out`, `slurm_post_ID.out`,
  `slurm_zarr_ID.out`) e `campaign_DATE_TIME.log`;
- `domain.txt`: i parametri e le cartelle usati.

Due modi, stesso risultato:

- il **pulsante** della pagina: il server del visualizzatore (`zarr_viewer/serve.py`) passa le richieste
  sotto `/wizard/api/` a `wizard_api.py`, che avvia `make_domain.sh` e ne riferisce l'avanzamento. Non
  esegue comandi arbitrari: solo un nome di dominio controllato e parametri numerici, una compilazione alla
  volta;
- la **riga di comando**: `make_domain.sh NAME key=value ...` (la pagina mostra il comando esatto per il
  dominio corrente). `gen_files.js` calcola i valori con lo stesso codice della pagina, eseguito con la
  shell `js`.

Un eseguibile che c'è già non viene ricompilato (`FORCE=1 make_domain.sh ...` per ricompilare).

Griglia e decomposizione non si cambiano a mano in `moloch360.inp`: si crea di nuovo il dominio con
`make_domain.sh`, in modo che il file di ingresso, l'eseguibile e il job Slurm usino gli stessi valori.

### main.sh: tutta la catena

`domain/NAME/scripts/main.sh YYYYMMDDHH [HOURS] [RUN_DIR] [LABEL]` esegue una previsione dall'inizio alla
fine: dati GFS e `premoloch` sul front-end, poi tre job Slurm in catena (modello, postprocessing, Zarr),
ognuno dei quali parte solo se il precedente è finito bene. La cartella della corsa (valore predefinito:
`RUN_DIR/NAME_YYYYMMDDHH`) riceve una propria copia dei file di ingresso in `config/`; i job sono quelli in
`scripts/` del dominio. I registri vanno in `domain/NAME/log/<nome della cartella della corsa>/`; un utente
che non può scrivere nella cartella del dominio li trova nella cartella della corsa, in `log/`.
`STEPS="post zarr"` ripete solo alcuni passi, `ZARR_OUT=dir` scrive l'archivio Zarr in un'altra cartella
del visualizzatore.

**I dati GFS** sono nella cartella GFS, una sottocartella per corsa:
`INIT_DATA/GFS/YYYYMMDDHH/GFS_YYYYMMDDHH+FFF.grib2`. `scripts/get_gfs.sh YYYYMMDDHH HOURS` la riempie: le
corse degli ultimi 8 giorni vengono dal filtro NOMADS (solo l'area del dominio), quelle più vecchie
dall'archivio pubblico NOAA su AWS (file globale ritagliato con `wgrib2` e cancellato subito). La cartella
è condivisa da tutti i domini: un file già presente viene usato solo se la sua area copre il dominio
(controllo fatto con `wgrib2`); altrimenti viene scaricato di nuovo sull'area che le contiene entrambe.
`GFS_BASE=dir` usa un'altra cartella di base (serve agli utenti che non possono scrivere in quella
condivisa), `GFS_DIR=dir` una cartella che contiene già i file della corsa.

**Campi costanti.** `land_par.bin` e `model_param_constant.bin` dipendono solo dalla griglia. premoloch li
calcola dai dataset globali nella prima corsa su un dominio, e `main.sh` li copia poi in `config/` del
dominio; nelle corse successive vengono collegati da lì e premoloch li legge invece di calcolarli (il
controllo è: entrambi i file presenti in `config/`). `make_domain.sh` li cancella quando cambia la griglia
del dominio. I file di ingresso scritti con i campi collegati differiscono da quelli della prima corsa solo
nell'ultima cifra della precisione singola (la pressione di 0.05 Pa al massimo nella prova).

### campaign.sh: una corsa al giorno su un periodo

`domain/NAME/scripts/campaign.sh [START] [END] [EXPERIMENTS]` (valori predefiniti
`20260601 20260930 "td:2 td-kf:3"`, esperimenti nella forma `name:nconvtype`) esegue `main.sh` per ogni
giorno e ogni esperimento, un esperimento dopo l'altro. I file GFS sono presi con `scripts/get_gfs.sh` e
conservati nella cartella GFS, dove li trovano entrambi gli esperimenti. Quando l'archivio Zarr di una
corsa è scritto, `model/`, `premodel/` e `post/` vengono cancellati: si archivia solo l'archivio Zarr. Le
corse sono in `RUN_DIR/NAME_<esperimento>_YYYYMMDDHH` (file `DONE` o `FAILED`); il registro della campagna
è `log/campaign_DATE_TIME.log`. La campagna si può fermare e riavviare: i giorni finiti vengono saltati. Le
opzioni (`HH`, `HRUN`, `NPAR`, `MAXQ`, `NIGHT`, `KEEP_MODEL`, `STEPS`) sono descritte in testa allo script.

## Come sono calcolati i valori

Presi dai sorgenti di MOLOCH (`common_routines.F90`, `premoloch.F90`, `moloch_module.F90`):

- i punti T sono in `ALON0 + (i−1)·DLON`, `ALAT0 + DLAT/2 + (j−1)·DLAT`; `(ALON0, ALAT0)` è l'angolo SO
  (punto V), in coordinate ruotate;
- la griglia è ruotata quando `|X0| > 0.01` oppure `|Y0| > 0.01`; `(X0, Y0)` è il centro di rotazione;
- **griglia non ruotata**: `X0 = Y0 = 0`, `ALON0 = centre − (NLON−1)/2·DLON`,
  `ALAT0 = centre − NLAT/2·DLAT`, e `DLON = DLAT / cos(latitude of the centre)` in modo che lì le celle
  siano quadrate;
- **griglia ruotata**: `X0, Y0` = centro del dominio, `DLON = DLAT`, `ALON0 = −(NLON−1)/2·DLON`,
  `ALAT0 = −NLAT/2·DLAT`;
- `DLAT = resolution in km / 111.195`, arrotondato a 4 decimali;
- decomposizione automatica: la coppia `nprocsx × nprocsy` che dà i sottodomini più vicini a un quadrato.

Con i valori di partenza la pagina dà esattamente la configurazione `slapis_4km` (646 × 458 punti,
`DLON=0.0375`, `DLAT=0.036`, `ALON0=-7.2007`, `ALAT0=7.82`, 14 × 12 processi su 6 nodi).

Il passo di tempo e il tempo di calcolo mostrati sono solo indicazioni, scalate dalla corsa di riferimento
di Niamey (342 × 338 × 60, 4 km, `dtstep` 45 s, 80 processi: 48 h di previsione in 1056 s): il passo di
tempo scala con la maglia, il tempo di calcolo con punti × passi / processi.

## File

| File | Scopo |
|---|---|
| `www/index.html` | la pagina |
| `www/core.js` | calcoli della griglia, della rotazione e della decomposizione |
| `www/app.js` | interfaccia e carta |
| `www/world.json` | carta del mondo (prodotta da `make_world.py`) |
| `make_world.py` | produce `world.json` dai file Natural Earth 1:50m in `geo/` |
| `../script/make_domain.sh` | crea la cartella di un dominio: file di ingresso, eseguibili, script |
| `../script/main_template.sh`, `../script/campaign_template.sh`, `../script/gfs_template.sh` | modelli di `scripts/main.sh`, `scripts/campaign.sh` e `scripts/get_gfs.sh` di ogni dominio |
| `../script/gen_files.js` | calcola i valori dalla riga di comando (usato da `make_domain.sh`) |
| `wizard_api.py` | lato server del pulsante di compilazione (caricato da `zarr_viewer/serve.py`) |
| `wizard_dirs.json` | facoltativo: cartelle proposte nel riquadro "Cartelle" al posto di quelle di `moloch360.conf` |
| `wizard_admin.key` | facoltativo: chiave chiesta dalla pagina per modificare `wizard_dirs.json` (non servita dal server web) |
| `test_core.js`, `test_app.js` | test, eseguiti con la shell SpiderMonkey: `js test_core.js`, `js test_app.js` |

Il JavaScript è scritto in ES5 perché si possa eseguire sul server con la vecchia shell `js`:
`test_core.js` controlla i calcoli rispetto alla configurazione di riferimento, `test_app.js` esegue
l'interfaccia con un documento finto (avvio, campi, mouse sulla carta, caricamento di una namelist).

## Limiti

- la carta è una semplice proiezione latitudine–longitudine; vicino ai poli e attraverso la linea del
  cambiamento di data non è utilizzabile;
- una griglia ruotata è sempre centrata sul suo centro di rotazione; una namelist caricata con un'altra
  scelta viene ricentrata, e la pagina lo dice;
- i livelli verticali, i livelli di suolo e gli altri parametri della namelist non sono gestiti;
- i test girano senza browser: il disegno sullo schermo non è stato controllato automaticamente.

Dati della carta: Natural Earth, pubblico dominio (naturalearthdata.com).
