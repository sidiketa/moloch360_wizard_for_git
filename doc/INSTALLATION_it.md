# moloch360 – guida all'installazione

Altre lingue: [English](INSTALLATION.md) · [français](INSTALLATION_fr.md)

Questa guida porta da un clone del pacchetto alla prima previsione. I passi sono otto; i primi cinque si
fanno una volta sola, gli ultimi tre per ogni dominio o corsa.

I passi 3, 4 e 6 si fanno in una volta sola con l'installazione guidata, dalla cartella del pacchetto:

```
./install.sh          # oppure: python3 install.py
```

Chiede la configurazione, compila ecRad e i programmi e propone un dominio di prova, che si può creare così
com'è, modificare o saltare. I passi qui sotto descrivono le stesse cose fatte a mano.

| Passo | Che cosa | Quanto dura |
|---|---|---|
| 1 | Controllare i prerequisiti | – |
| 2 | Procurarsi ecCodes e i dati | dipende dallo scarico (circa 47 GB) |
| 3 | Clonare il pacchetto e scrivere `moloch360.conf` | pochi minuti |
| 4 | Compilare ecRad e gli strumenti | circa 4 minuti |
| 5 | Preparare il visualizzatore (facoltativo) | pochi minuti, più 100 MB di scarico |
| 6 | Creare un dominio | circa 1 minuto |
| 7 | Lanciare una previsione | dipende dal dominio |
| 8 | Guardare i risultati | – |

Nel seguito `M360` indica la cartella del pacchetto.

## 1. Prerequisiti

Devono essere già presenti sulla macchina:

| Che cosa | A che cosa serve | Note |
|---|---|---|
| Compilatore Fortran con MPI | compilare e far girare il modello | provato: ifort 19.0.3 con OpenMPI 4.0.3 |
| GNU make, bash, awk | compilazione e script | |
| zlib (`libz`) | blocchi Zarr scritti da postmoloch | di norma è già nel sistema |
| Python 3.6 o successivo | assemblaggio degli Zarr, server web | |
| `js` (shell SpiderMonkey) | calcoli della griglia in `make_domain.sh` | su CentOS 7: pacchetto `js` |
| `curl` e `wgrib2` | scarico e ritaglio dei dati GFS | `wgrib2` è indispensabile per le date più vecchie di 8 giorni |
| Slurm | modello, postprocessing e Zarr come job | gli script di lancio lo usano sempre |

Con gfortran il pacchetto ha le opzioni pronte (`config/make.inc.gfortran`, da gfortran 10 in poi) ma non è
stato provato.

## 2. ecCodes e dati

Queste cose non sono nel pacchetto. Possono stare ovunque: i percorsi si scrivono al passo 3.

**ecCodes** (provato: 2.31.0), compilato con lo stesso compilatore Fortran usato per MOLOCH. Servono
cmake 3.12 o successivo e i compilatori C e C++. Le opzioni usate per l'installazione di prova, con i
compilatori Intel:

```
mkdir eccodes-build && cd eccodes-build
CC=icc CXX=icpc FC=ifort cmake ../eccodes-2.31.0-Source \
  -DCMAKE_INSTALL_PREFIX=/percorso/di/eccodes -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_C_FLAGS="-O2 -fPIC" -DCMAKE_CXX_FLAGS="-O2 -fPIC" -DCMAKE_Fortran_FLAGS="-O2 -fPIC" \
  -DENABLE_FORTRAN=ON -DBUILD_SHARED_LIBS=OFF -DENABLE_MEMFS=OFF -DENABLE_NETCDF=OFF \
  -DENABLE_JPG=OFF -DENABLE_PNG=OFF -DENABLE_AEC=OFF -DENABLE_PYTHON=OFF -DENABLE_EXAMPLES=OFF
make -j 8 && make install
```

Dopo l'installazione la cartella di ecCodes non va spostata: la libreria ricorda dove sono le sue
definizioni e i suoi file campione. L'opzione `-DCMAKE_INSTALL_LIBDIR=lib` serve perché il Makefile di
moloch360 cerca le librerie in `ECCODES/lib` (su alcuni sistemi ecCodes le metterebbe in `lib64`).

**Dati statici globali** per premoloch, circa 46 GB, tutti nella stessa cartella (link da definire):

```
orogr_global_latlon_1km.bin            soil_fao_global_latlon_8km.bin     worldexp.dat
veget_global_latlon_1km.bin            vegtype_GLC2000_global_latlon_1km.bin
ecmwf_glob_0_25_lsm.bin                ecmwf_ifs_1979_2014_t2_clim.bin
lai_global_latlon_1km_day*.bin         fveg_global_latlon_1km_day*.bin
```

**Climatologie per ecRad**, circa 1,1 GB, da https://www.isac.cnr.it/dinamica/geo_dataset/ :

```
ecrad_aerosol_cams_3d_climatology_47r1.txt
ecrad_greenhouse_gas_climatology_46r1.txt
```

Gli altri file di ecRad sono già nel pacchetto.

**Dati iniziali**: basta una cartella vuota in cui si possa scrivere. I GFS vengono scaricati al passo 7.

## 3. Pacchetto e configurazione

```
git clone <indirizzo> moloch360
cd moloch360
./configure.sh        # oppure: python3 configure.py
```

Il launcher chiede i valori uno alla volta e propone quelli che trova sul sistema (compilatore, moduli
caricati, ecCodes); le cartelle dei dati vanno indicate da chi installa. Invio accetta la proposta, `-`
lascia vuoto un valore. Avvisa quando qualcosa non torna (ecCodes compilato con un altro compilatore, una
cartella che non esiste, un file che manca) ma lascia proseguire, così la configurazione si può completare
dopo. Alla fine scrive `config/moloch360.conf`, l'unico file in cui si indicano le cartelle: lo leggono il
Makefile e tutti gli script. Per cambiare un valore, rilanciare il launcher o modificare il file.

| Chiave | Che cosa scrivere |
|---|---|
| `COMPILER` | `ifort` oppure `gfortran` |
| `ENV_SETUP` | comandi che preparano compilatore e MPI, per esempio `"module load ..."`; vuoto se sono già nel PATH |
| `ECCODES` | cartella di ecCodes (quella con `bin`, `include`, `lib`, `share`) |
| `STATIC_DATA` | cartella dei dati statici |
| `ECRAD_CLIM` | cartella delle due climatologie di ecRad; vuoto se stanno con i dati statici |
| `INIT_DATA` | cartella dei dati iniziali; i GFS andranno in `INIT_DATA/GFS/YYYYMMDDHH` |
| `DOMAIN_DIR`, `RUN_DIR`, `ZARR_WWW`, `BUILD_DIR` | domini, corse, cartella del visualizzatore, compilazioni; lasciate vuote stanno nel pacchetto (`domain/`, `run/`, `zarr_viewer/www`, `build/`) |

Regole di scrittura: `CHIAVE=valore` senza spazi attorno a `=`, nessun commento sulla stessa riga, virgolette
doppie se il valore contiene spazi, percorsi senza spazi.

Le corse occupano molto spazio finché i file del modello non vengono cancellati: conviene mettere `RUN_DIR`
su un disco capiente. Sui cluster, `M360`, `DOMAIN_DIR`, `RUN_DIR` e `ZARR_WWW` devono essere visibili anche dai
nodi di calcolo.

Controllo:

```
source script/m360_env.sh
which $COMPILER mpif90 grib_ls       # devono rispondere tutti e tre
```

## 4. Compilazione

```
make ecrad          # libreria di radiazione, in build/ecrad            (circa 2 minuti)
make tools          # premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
ls build/bin        # i quattro eseguibili
```

`make` carica da solo l'ambiente del compilatore (`ENV_SETUP` della configurazione): non serve caricarlo
prima nella shell. `source script/m360_env.sh` serve solo per lavorare a mano, per esempio per chiamare
direttamente `ifort` o i comandi di ecCodes.

Questi programmi non dipendono dalla griglia e non vanno più ricompilati. Il modello sì: ha griglia e
numero di processi MPI fissati alla compilazione, e lo compila il passo 6 per ogni dominio.

Tutto il compilato sta in `build/`; i sorgenti in `src/` non vengono toccati. `make clean` cancella oggetti
ed eseguibili di MOLOCH, non ecRad.

## 5. Visualizzatore (facoltativo)

Serve per guardare le previsioni nel browser e per usare il wizard dei domini dalla pagina web.

```
cd zarr_viewer
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh                  # confini, fiumi, città: circa 100 MB, una volta sola
./serve.sh                    # porta 8765, solo sulla macchina stessa
```

`requirements.txt` ha le versioni per Python 3.6; con un Python più recente servono numpy, xarray, zarr
versione 2, numcodecs, netCDF4.

Da un altro computer si raggiunge il server con un tunnel ssh, da lasciare aperto:

```
ssh -L 8765:localhost:8765 UTENTE@MACCHINA
```

e poi nel browser `http://localhost:8765/` (visualizzatore) oppure `http://localhost:8765/wizard/`
(wizard). Altri dettagli in `zarr_viewer/README.md`.

Senza questo passo le previsioni si fanno lo stesso: l'archivio Zarr viene assemblato con il Python di
sistema. Manca solo `layers.json`, il file dei livelli geografici disegnati dal visualizzatore.

## 6. Creare un dominio

Dalla riga di comando:

```
script/make_domain.sh NOME chiave=valore ...
```

Esempio, dominio di 646 x 458 punti a 4 km centrato sul Sahel, 168 processi su 6 nodi da 28 core:

```
script/make_domain.sh sahel_4km clon=4.9 clat=16.1 dlat=0.036 nlon=646 nlat=458 nlev=60 \
    nodes=6 cpn=28 tasks=168 partition=NOME_PARTIZIONE
```

Chiavi principali: `clon`, `clat` (centro), `dlat` (passo in gradi), `nlon`, `nlat`, `nlev` (punti e
livelli), `rotated` (0 o 1), `nodes`, `cpn` (core per nodo), `tasks` (processi MPI), `partition`
(partizione Slurm). L'elenco completo è in testa a `make_domain.sh`. I punti chiesti vengono aggiustati in
modo che la griglia si divida esattamente tra i processi.

Oppure dalla pagina del wizard (passo 5), che mostra il dominio sulla carta e ha un pulsante che lancia lo
stesso script.

Risultato in `DOMAIN_DIR/NOME`:

| Cartella | Contenuto |
|---|---|
| `config/` | `moloch360.inp` (griglia, processi, parametri di premoloch e del modello) e `postmoloch.inp` |
| `bin/` | il modello compilato per questo dominio, premoloch, postmoloch, convert_shf_to_grib2 |
| `scripts/` | `main.sh`, `campaign.sh`, `get_gfs.sh` e i job Slurm |
| `log/` | registri della compilazione e delle corse |

Prima di lanciare, controllare in `config/`:

- in `moloch360.inp`, gruppo `&model`: passo di tempo, schema di convezione, frequenza delle uscite.
  Griglia e processi non si cambiano a mano: si rifà il dominio, che conserva il gruppo `&model`;
- in `postmoloch.inp`: i campi da produrre e i due formati di uscita, `OUTPUT_FORMAT_GRIB2` e
  `OUTPUT_FORMAT_ZARR`.

## 7. Lanciare una previsione

```
DOMAIN_DIR/NOME/scripts/main.sh YYYYMMDDHH ORE
```

Esempio: `main.sh 2026112500 48` fa una previsione di 48 ore dall'analisi GFS del 25 novembre 2026 alle 00.
Lo script:

1. scarica i GFS e li ritaglia sul dominio, in `INIT_DATA/GFS/YYYYMMDDHH`;
2. esegue premoloch sulla macchina da cui è lanciato;
3. mette in coda tre job Slurm in catena: modello, postprocessing, archivio Zarr.

Poi esce. La corsa sta in `RUN_DIR/NOME_YYYYMMDDHH`, i registri in `DOMAIN_DIR/NOME/log/NOME_YYYYMMDDHH/`.
La coda si guarda con `squeue -u $USER`.

Varianti utili (variabili da scrivere davanti al comando):

| Variabile | Effetto |
|---|---|
| `STEPS="post zarr"` | rifà solo i passi indicati (tra `gfs pre model post zarr`) |
| `GFS_DIR=cartella` | usa file GFS già presenti, senza scaricare |
| `ZARR_OUT=cartella` | scrive lo Zarr in un'altra cartella del visualizzatore |

Per una serie di corse, una al giorno su un periodo: `scripts/campaign.sh INIZIO FINE "nome:nconvtype"`;
le istruzioni sono in testa allo script.

## 8. Risultati

| Che cosa | Dove |
|---|---|
| File GRIB2, uno per scadenza | `RUN_DIR/NOME_YYYYMMDDHH/post/grib2/` |
| Archivio Zarr | `ZARR_WWW/data/moloch_YYYYMMDDHH_NOME.zarr` |
| Elenco delle corse del visualizzatore | `ZARR_WWW/stores.json` |

Nel visualizzatore la corsa compare nel menu dopo aver ricaricato la pagina.

## Aggiornare il pacchetto

```
git pull
source script/m360_env.sh
make tools
```

Se sono cambiati i sorgenti del modello, rifare i domini con `FORCE=1 script/make_domain.sh NOME ...`
(ricompila anche se l'eseguibile c'è già). `moloch360.conf`, `build/`, `domain/` e `run/` non sono in git e
non vengono toccati.

## Problemi frequenti

| Messaggio o sintomo | Causa e rimedio |
|---|---|
| `config/moloch360.conf non trovato` | manca il passo 3: lanciare `./configure.sh` oppure `python3 configure.py` |
| `ecRad non compilato in ...` | eseguire `make ecrad` |
| errori su `eccodes.mod` o `-leccodes` in compilazione | `ECCODES` sbagliato, oppure ecCodes compilato con un altro compilatore |
| `(NLON-2) non e multiplo di NPROCSX` | griglia e processi scritti a mano in `moloch360.inp`: rifare il dominio con `make_domain.sh` |
| `check values of nprocsx and nprocsy` nel registro del modello | il job chiede un numero di processi diverso da quello dell'eseguibile: rifare il dominio con `tasks` giusto |
| `... not found in ... (ECRAD_CLIM in moloch360.conf)` | mancano le due climatologie di ecRad |
| `Not found the sample of GRIB file` | la cartella di ecCodes è stata spostata dopo l'installazione: reinstallarlo, oppure indicare i campioni con la variabile `ECCODES_SAMPLES_PATH` |
| premoloch aspetta `Input file grib_001 not available` | mancano i file GFS della corsa in `INIT_DATA/GFS/YYYYMMDDHH` |
| `griglia non gestita (rotated_ll)` nell'assemblaggio dello Zarr | lo Zarr richiede una griglia non ruotata; i GRIB2 vengono scritti comunque |
| pagina del visualizzatore vuota | il tunnel ssh è chiuso, oppure il server non è avviato |

## Che cosa è stato provato

Con ifort 19.0.3, OpenMPI 4.0.3 ed ecCodes 2.31.0 su CentOS 7: compilazione di ecRad, degli strumenti e
del modello; creazione di un dominio; `main.sh` fino al preprocessing; modello, postprocessing e
assemblaggio dello Zarr lanciati a mano, con risultati uguali a quelli dell'installazione precedente.
Non ancora provati dentro questo pacchetto: i tre job Slurm in catena, la campagna, il pulsante del wizard
e la compilazione con gfortran.
