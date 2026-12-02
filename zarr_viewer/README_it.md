# Visualizzatore Zarr di MOLOCH

Altre lingue: [English](README.md) · [français](README_fr.md)

Versione 1.0, come inclusa nel pacchetto moloch360.

Un piccolo visualizzatore web per le previsioni del modello MOLOCH (CNR-ISAC). L'uscita di `postmoloch` viene
messa una volta sola in un archivio [Zarr](https://zarr.dev); il browser poi legge i blocchi Zarr
direttamente via HTTP e disegna le mappe. Non c'è un server di mappe e non c'è nessuna libreria JavaScript:
una pagina HTML, un server di file statici.

È stato scritto al LaMMA per la formazione SLAPIS (Firenze, novembre–dicembre 2026) per guardare le corse sul
Sahel e per confrontare gli esperimenti tra loro e con la stima di pioggia da satellite TAMSAT.

## Che cosa fa

- mappe di tutti i campi della corsa: campi di superficie, livelli di pressione, livelli del suolo;
- pioggia: oraria, su una finestra mobile di 3, 6, 12 o 24 h, cumulata dall'inizio della corsa;
- vento: velocità a colori, direzione con frecce o barbe OMM, in m/s, km/h o kt;
- palette: le palette a classi delle mappe del LaMMA (pioggia, vento, temperatura, pressione, copertura
  nuvolosa, umidità) e palette continue, con la legenda sopra la mappa;
- zoom (rotella o pulsanti) e spostamento (trascinare con il tasto sinistro), valore sotto il cursore, serie
  temporale nel punto cliccato, animazione;
- livelli statici: coste, confini di stato, province, fiumi, laghi, strade principali, città, reticolo;
- `compare.html`: due mappe affiancate, sincronizzate (variabile, scadenza, zoom, palette, opzioni, cursore);
- interfaccia in francese, italiano e inglese.

## Contenuto

| File | A che cosa serve |
|---|---|
| `parts2zarr.py` | parti Zarr scritte da `postmoloch` → archivio Zarr, e aggiornamento dell'elenco delle corse |
| `grib2zarr.py` | file GRIB2 di una corsa → archivio Zarr, e aggiornamento dell'elenco delle corse |
| `zarr_job.sh` | job Slurm che esegue uno dei due su un nodo |
| `tamsat2zarr.py` | pioggia giornaliera TAMSAT → archivio Zarr sul dominio del modello |
| `make_layers.py` | livelli statici per l'area coperta dagli archivi (chiamato dai due convertitori) |
| `get_geo.sh` | scarica i file Natural Earth che servono a `make_layers.py` |
| `serve.sh`, `serve.py` | server HTTP per la cartella `www` |
| `www/index.html` | il visualizzatore |
| `www/compare.html` | due visualizzatori affiancati |
| `www/wizard` | collegamento alla pagina del wizard dei domini (`../domain_wizard/www`) |
| `requirements.txt` | pacchetti Python |

Creati quando gli strumenti vengono eseguiti, e non compresi nel repository: `venv/`, `geo/`, `tamsat/`,
`www/data/`, `www/stores.json`, `www/layers.json`.

## Requisiti

- Python 3.6 o successivo. A `parts2zarr.py` non serve altro. A `grib2zarr.py`, `tamsat2zarr.py` e
  `make_layers.py` servono i pacchetti di `requirements.txt` (numpy, xarray, zarr versione 2, numcodecs,
  netCDF4; netCDF4 serve solo a `tamsat2zarr.py`);
- solo per `grib2zarr.py`: gli strumenti a riga di comando di ecCodes `grib_ls` e `grib_set` nel `PATH`
  (`source ../script/m360_env.sh` ce li mette). Non serve nessuna libreria GRIB per Python;
- un browser recente (Firefox, Chrome, Edge, Safari): la pagina usa `DecompressionStream`.

## Installazione

Nella cartella `zarr_viewer` del pacchetto:

```
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh                      # livelli Natural Earth, circa 100 MB, una volta sola
```

La cartella servita dal visualizzatore, in cui vengono scritti gli archivi, è `ZARR_WWW` di `moloch360.conf`
(`zarr_viewer/www` se lasciata vuota).

## Mettere una corsa nel visualizzatore

Ci sono due modi; entrambi danno un archivio con la stessa struttura e gli stessi nomi delle variabili.

### Direttamente da postmoloch

Con `OUTPUT_FORMAT_ZARR = .T.` in `postmoloch.inp`, `postmoloch` scrive ogni campo anche come blocco Zarr
compresso, nella cartella `zarr_parts` del postprocessing: una sottocartella per scadenza, con i blocchi e
un indice. Quando tutte le scadenze sono pronte:

```
python3 parts2zarr.py PARTS_DIR [WWW_DIR] [LABEL]
```

- `PARTS_DIR`: la cartella `post/zarr_parts` della corsa;
- `WWW_DIR`: cartella servita dal visualizzatore, `./www` se non indicata;
- `LABEL`: nome breve dell'esperimento (lettere, cifre, `-`, `_`). Serve per tenere più corse con la stessa
  data di inizio, e compare nel menu del visualizzatore.

I blocchi non vengono riletti: vengono collegati nell'archivio (hard link; copiati se le due cartelle sono
su dischi diversi) e vengono scritti i metadati. Ci vogliono pochi secondi. I valori sono quelli a 32 bit
del postprocessing, senza l'arrotondamento a 16 bit dei file GRIB2.

### Dai file GRIB2

```
source ../script/m360_env.sh      # mette grib_ls e grib_set nel PATH
venv/bin/python grib2zarr.py [-j N] GRIB2_DIR [WWW_DIR] [LABEL]
```

- `GRIB2_DIR`: cartella con i file `moloch_YYYYMMDDHH_*.grib2`, uno per scadenza
  (`post/grib2` per tutti i campi, `post/grib2_shf` per i soli campi di superficie);
- `-j N`: legge N file GRIB2 contemporaneamente.

In entrambi i casi il risultato è `WWW_DIR/data/moloch_YYYYMMDDHH[_LABEL].zarr`. La corsa viene aggiunta a
`WWW_DIR/stores.json` e `WWW_DIR/layers.json` viene ricostruito per l'area coperta da tutti gli archivi
(`parts2zarr.py` lo ricostruisce solo se i pacchetti Python di `requirements.txt` sono disponibili). Rifare
una corsa con la stessa data e la stessa etichetta la sostituisce.

Per togliere una corsa dal visualizzatore, cancellare la sua cartella `.zarr` e la sua voce in `stores.json`.

### Sul cluster, con Slurm

`zarr_job.sh` fa lo stesso lavoro su un nodo di calcolo:

```
sbatch zarr_job.sh GRIB2_DIR [LABEL] [WWW_DIR]
```

Se la cartella `zarr_parts` è accanto a `GRIB2_DIR` esegue `parts2zarr.py`; altrimenti esegue
`grib2zarr.py`, leggendo i file GRIB2 in parallelo (un file per core). `WWW_DIR` è `ZARR_WWW` di
`moloch360.conf` se non indicata.

Slurm esegue una copia dello script, che da sola non riesce a trovare il pacchetto. `make_domain.sh` scrive
il percorso del pacchetto nella copia che fa per ogni dominio (`domain/NAME/scripts/zarr_job.sh`), ed è
quella che si usa di norma:

```
sbatch /path/to/domain/NAME/scripts/zarr_job.sh $PWD/post/grib2 tiedtke
```

Per sottomettere direttamente il file di questa cartella, indicare lo script di ambiente:

```
sbatch --export=ALL,M360_ENV=/path/to/moloch360/script/m360_env.sh zarr_job.sh GRIB2_DIR [LABEL]
```

L'uscita del job è in `slurm_zarr_<jobid>.out`, nella cartella in cui è stato dato `sbatch`; termina con
`grib2zarr exit code: 0` e il tempo impiegato. Il job usa un solo nodo perché i convertitori sono programmi
Python e non MPI. `WWW_DIR` deve essere scrivibile dall'utente che sottomette il job, e visibile dai nodi di
calcolo. Per un altro cluster, modificare le righe `#SBATCH` (partizione, core) in testa allo script.

Misurato con `grib2zarr.py` sul dominio di Niamey (342 × 338), con 146 campi per scadenza
(`post/grib2`): 7 scadenze in 49 s (archivio di 0,3 GB), 49 scadenze in 273 s (archivio di 1,7 GB).

## Pioggia TAMSAT

```
venv/bin/python tamsat2zarr.py YYYYMMDDHH NDAYS [WWW_DIR]
```

Scarica le stime giornaliere di pioggia TAMSAT v3.1 (Università di Reading, 0,0375°) che si sovrappongono a
una corsa che inizia a `YYYYMMDDHH` e dura `NDAYS` giorni, le ritaglia sull'area degli archivi MOLOCH con la
stessa data di inizio (almeno uno deve esserci già) e scrive `WWW_DIR/data/tamsat_YYYYMMDDHH.zarr`. I file
NetCDF originali restano in `tamsat/`.

Un giorno TAMSAT D è la pioggia dalle 06 UTC di D alle 06 UTC di D+1. Nell'archivio il tempo è la fine del
giorno, in ore dall'inizio della corsa, quindi il giorno che finisce a +30 h si confronta con la "pioggia in
24 h" del modello a +30 h. Variabili: `rfe` (le 24 h) e `rfe_acc` (somma dei giorni che cominciano dopo
l'inizio della corsa).

## Avviare il visualizzatore

```
./serve.sh [PORT]                 # porta 8765 se non indicata, solo su 127.0.0.1
BIND=0.0.0.0 ./serve.sh           # su tutte le interfacce di rete
```

Poi aprire `http://localhost:8765/` (una mappa), `http://localhost:8765/compare.html` (due mappe) oppure
`http://localhost:8765/wizard/` (wizard dei domini). `BIND` deve stare sulla stessa riga del comando.

Se la porta del server non è raggiungibile dal proprio computer, aprire un tunnel ssh e lasciarlo aperto:

```
ssh -L 8765:127.0.0.1:8765 USER@SERVER
```

e usare `http://localhost:8765/`. Una pagina vuota o un timeout vogliono quasi sempre dire che il tunnel è
chiuso.

`serve.py` è il server di file standard di Python con un thread per connessione (il server di Python 3.6
gestisce una connessione alla volta e viene bloccato da una connessione inattiva del browser) e senza cache
della pagina e degli elenchi. Passa anche le richieste della pagina del wizard a
`domain_wizard/wizard_api.py`. Per il solo visualizzatore si può usare al suo posto qualsiasi server web che
serva file statici: pubblicare la cartella `www`.

## Usare il visualizzatore

- **Previsione**: le corse di `stores.json`, con data di inizio, etichetta e durata.
- **Variabile**: pioggia, vento, superficie, livelli di pressione, suolo. Quando serve compare un menu dei
  livelli.
- **Scadenza**: cursore o ▶ per l'animazione; l'etichetta dà l'ora di previsione e l'ora di validità (UTC).
- **Palette**: "automatica" usa la palette a classi del LaMMA per la variabile, quando esiste; le altre voci
  sono palette continue. Opzioni: scala fissa su tutta la corsa, palette invertita, sfumatura.
- **Vento sulla mappa**: nessuno, frecce o barbe, disegnati sopra qualsiasi variabile.
- **Livelli**: livelli statici accesi o spenti.
- **Mouse**: rotella o +/− per lo zoom, trascinare con il tasto sinistro per spostare, doppio clic o ⟲ per
  il dominio intero, clic per la serie temporale nel punto. Il valore sotto il cursore segue il puntatore.
- **compare.html**: ogni mappa ha i suoi comandi; con "Sincronizzare" spuntato, quello che si fa su una
  mappa viene ripetuto sull'altra. Il tempo è sincronizzato per ora di validità: un archivio che non ha
  quell'ora resta dov'è. Tra una corsa del modello e TAMSAT, la "pioggia in 24 h" è abbinata a `rfe` e la
  cumulata totale a `rfe_acc`.

## Come funziona

`postmoloch` (file `src/common/write_zarr_part.F90` del pacchetto) scrive ogni campo come un blocco di
numeri in virgola mobile a 32 bit little-endian compressi con zlib, e una riga di indice con il nome, le
unità e il livello che ecCodes dà al messaggio GRIB2 codificato dallo stesso campo. `parts2zarr.py` legge
gli indici di tutte le scadenze e scrive i metadati dell'archivio attorno ai blocchi.

`grib2zarr.py` prende i metadati di ogni messaggio GRIB da `grib_ls -j`, e i valori riscrivendo il file con
`grib_set -r -s packingType=grid_ieee`: la sezione 7 di ogni messaggio è allora una semplice sequenza di
numeri in virgola mobile a 32 bit big-endian, letta con numpy. I campi sono raccolti in un Dataset di xarray
e scritti con `to_zarr`.

Struttura di un archivio (Zarr versione 2, metadati consolidati in `.zmetadata`, zlib livello 5, numeri in
virgola mobile a 32 bit, latitudini da sud a nord):

| Campi | Dimensioni | Blocchi |
|---|---|---|
| livello singolo | `(time, lat, lon)` | uno per scadenza |
| livelli di pressione | `(time, plev, lat, lon)` | uno per scadenza e livello |
| livelli del suolo | `(time, depth, lat, lon)` | uno per scadenza e livello |

`time` è in ore dall'inizio della corsa (attributo globale `init`). Ogni variabile ha `long_name`,
`units` e, per ogni livello, `range_min` e `range_max` su tutta la corsa (usati per la scala di colori fissa).
`tp` è la pioggia dell'ultima ora e `tp_acc`, aggiunta dai convertitori, la sua somma dall'inizio.
Gli archivi si aprono anche con `xarray.open_zarr(path, consolidated=True)`.

Un blocco è una mappa intera, quindi la pagina scarica esattamente la mappa che mostra: prende
`store/variable/t.0.0` (oppure `t.l.0.0`), lo decomprime con `DecompressionStream("deflate")` e lo disegna
su un canvas. La velocità del vento, la pioggia sulle finestre mobili e l'abbinamento con TAMSAT sono
calcolati nel browser. In `compare.html` la pagina è caricata due volte in due riquadri, che si scambiano le
azioni dell'utente con `postMessage`.

## Limiti

- solo griglie regolari latitudine–longitudine scandite da sud a nord; `grib2zarr.py` non gestisce le
  bitmap dei valori mancanti;
- i parametri GRIB a cui ecCodes non sa dare un nome ricevono un nome nella tabella `UNKNOWN` dei due
  convertitori (`tp`, `evap`, `snow`: nomi scelti qui dalle tabelle dei parametri dell'OMM) oppure `pD_C_N`;
- il campo che postmoloch codifica come "temperatura virtuale" (`vtmp`) ha valori tra 0 e 15: probabilmente
  è un'altra grandezza; viene mostrato così com'è;
- la serie temporale in un punto legge una mappa intera per ogni scadenza;
- le pagine sono state sviluppate su un server senza browser e verificate con l'uso, non con test automatici.

## Fonti dei dati e riconoscimenti

- Modello MOLOCH: CNR-ISAC, Bologna.
- Palette a classi: riprese dalle legende delle mappe dei modelli del LaMMA (www.lamma.toscana.it).
- Livelli statici: Natural Earth, pubblico dominio (naturalearthdata.com).
- Stime di pioggia: TAMSAT Research Group, Università di Reading (www.tamsat.org.uk).

Il visualizzatore è distribuito con il pacchetto moloch360: vedere il file `LICENSE` nella sua radice.
