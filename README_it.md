# moloch360

Altre lingue: [English](README.md) · [français](README_fr.md)

Pacchetto per compilare e usare il modello meteorologico MOLOCH (CNR-ISAC), estratto dalla distribuzione
`globo-bolam-moloch` versione 26.2 (aprile 2026). Contiene solo quello che serve a MOLOCH: i sorgenti di
BOLAM, GLOBO e della grafica `plgribfa` non ci sono.

Stato: bozza. Compilazione, creazione di un dominio, preprocessing, modello, postprocessing e archivio
Zarr sono provati con ifort 19, lanciati a mano; i job Slurm in catena, la campagna e la pagina del wizard
non sono ancora stati provati dentro il pacchetto.

Per installare: [doc/INSTALLATION_it.md](doc/INSTALLATION_it.md).

## Contenuto

```
INSTALL_it.md            guida rapida all'installazione (anche INSTALL.md, INSTALL_fr.md)
wizard.sh                wizard web a quattro tab: installazione, domini, corse, visualizzatore (doc/WIZARD_it.md)
install.sh, install.py   installazione guidata, la prima cosa da lanciare: configurazione, compilazione di
                         ecRad e dei programmi, creazione di un dominio di prova
configure.sh, configure.py  solo la configurazione guidata: scrivono config/moloch360.conf
Makefile                 compilazione di ecRad, degli strumenti e del modello
src/moloch/              modello, premoloch, postmoloch (sorgenti ISAC con le modifiche elencate sotto)
src/common/              routine comuni usate da MOLOCH (suolo, lettura e scrittura GRIB2, meteogrammi)
src/ecrad_1p6p1_isac/    ecRad 1.6.1, versione ISAC, con i file dei parametri di radiazione
script/                  tutti gli script: m360_env.sh (ambiente comune), make_domain.sh (crea un dominio)
                         con i modelli degli script di un dominio, gen_dimensions.sh, script di lancio
                         di premoloch, modello e postprocessing
config/                  esempi di moloch360.inp e postmoloch.inp; opzioni dei compilatori (make.inc.*);
                         moloch360.conf.example; testi della configurazione guidata
domain_wizard/           wizard dei domini: pagina web e la sua parte server (il pulsante chiama script/make_domain.sh)
zarr_viewer/             visualizzatore Zarr: pagine web, server, convertitori GRIB2 e TAMSAT
doc/                     guida all'installazione (italiano, francese, inglese);
                         modifiche_sorgenti_isac.diff: differenze rispetto ai sorgenti ISAC 26.2
------------------------ non in git:
config/moloch360.conf    la configurazione dell'utente (scritta da configure.sh o configure.py)
build/                   tutto il compilato: ecrad/ (libreria), bin/ (eseguibili), oggetti
domain/NOME/             un dominio: config/ (file di input), bin/ (eseguibili copiati da build/bin),
                         scripts/ (lancio), log/
run/                     corse
```

Non sono nel pacchetto e vanno procurati a parte:

| Che cosa | Dove |
|---|---|
| MPI (provato: OpenMPI 4.0.3) | link da definire |
| ecCodes (provato: 2.31.0), compilato con lo stesso compilatore Fortran | link da definire |
| zlib (`libz`), di norma già nel sistema | pacchetto del sistema |
| Dati statici globali per premoloch (orografia, suolo, vegetazione; circa 46 GB) | link da definire |
| Climatologie di aerosol e gas serra per ecRad (circa 1,1 GB) | https://www.isac.cnr.it/dinamica/geo_dataset/ (vedi `src/ecrad_1p6p1_isac/README.txt`) |
| Ambiente Python del visualizzatore (`zarr_viewer/venv`) e suoi dati geografici | vedi `zarr_viewer/README_it.md` |

## Wizard web

```
./wizard.sh
```

Gli stessi passi si possono fare nel browser: una pagina con quattro tab per configurazione e compilazione,
domini, corse e visualizzatore. Vedere [doc/WIZARD_it.md](doc/WIZARD_it.md).

## Installazione guidata

```
./install.sh          # oppure: python3 install.py
```

È la via più rapida dal pacchetto appena scaricato a un modello pronto a girare. Fa quattro passi e salta
quelli già fatti: la configurazione guidata descritta qui sotto, `make ecrad`, `make tools` e la creazione
di un dominio di prova (4 km sul Sahel), che compila anche il modello. Per il dominio mostra le partizioni
Slurm che trova e propone nodi e core; il dominio si può creare come proposto, cambiare valore per valore,
oppure saltare. Dopo un errore si corregge e si rilancia. Opzioni: `--lang en|fr|it`, `--yes` (nessuna
domanda), `--no-domain`. I paragrafi seguenti descrivono gli stessi passi fatti a mano.

## Configurazione generale

```
./configure.sh        # oppure: python3 configure.py
```

La configurazione guidata è la prima cosa da lanciare. Cerca sul sistema i compilatori, MPI, ecCodes e gli
altri programmi e propone quello che trova; le cartelle dei dati le chiede senza proporre nulla. Alla fine
scrive `config/moloch360.conf`. I due launcher fanno la stessa cosa: a `configure.sh` basta bash 4, a
`configure.py` serve Python 3. Opzioni: `--lang en|fr|it`, `--yes` (nessuna domanda), `--set CHIAVE=VALORE`.
Si può rilanciare in qualsiasi momento: vengono proposti i valori attuali e il file precedente resta come
`config/moloch360.conf.old`. Senza launcher: copiare `config/moloch360.conf.example` in
`config/moloch360.conf` e modificarlo.

`config/moloch360.conf` è l'unico posto in cui si scrivono le cartelle: ecCodes, dati statici, climatologie di
ecRad, dati iniziali, domini, corse, cartella del visualizzatore, compilazioni. Lo leggono il Makefile e,
attraverso `script/m360_env.sh`, tutti gli script, compresi quelli generati per ogni dominio: questi lo
rileggono a ogni lancio, quindi se una cartella cambia non vanno rigenerati. Contiene anche il compilatore
(`COMPILER`) e i comandi che ne preparano l'ambiente (`ENV_SETUP`, per esempio `module load ...`).

Per lavorare a mano nella shell: `source script/m360_env.sh`.

## Compilazione

```
source script/m360_env.sh
make ecrad        # una volta sola: libreria in build/ecrad (circa 2 minuti)
make tools        # una volta sola: premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
```

Questi programmi non dipendono dalla griglia: premoloch la legge da `moloch360.inp` quando parte,
postmoloch dai file del modello. Solo il modello ha griglia e numero di processi MPI fissati alla
compilazione (`dimensions.inc`), e va compilato per ogni dominio: lo fa `make_domain.sh`.

## Creare un dominio

```
script/make_domain.sh NOME chiave=valore ...      # oppure il pulsante del wizard
```

Scrive `domain/NOME/config/moloch360.inp` e `postmoloch.inp`, genera `dimensions.inc`, compila il modello
in `build/` (`make model INP=...`), copia in `domain/NOME/bin` il modello e gli strumenti, e scrive in
`domain/NOME/scripts` gli script di lancio (`main.sh`, `campaign.sh`, i job Slurm). Va ripetuto quando
cambiano la griglia o il numero di processi.

## File di input

Rispetto alla distribuzione ISAC i file sono due invece di cinque.

**`moloch360.inp`** sostituisce `premoloch.inp`, `moloch.inp` e `dimensions.inc`. Contiene tre gruppi:

| Gruppo | Letto da | Contenuto |
|---|---|---|
| `&PARAM_DIMENSIONS` | `script/gen_dimensions.sh` | NPROCSX, NPROCSY: processi MPI nelle due direzioni |
| `&PARAM_PREMOLOCH` | premoloch | griglia, livelli di suolo, dati in ingresso (come `premoloch.inp`) |
| `&MODEL` | moloch | parametri della corsa (come `moloch.inp`) |

`dimensions.inc` non si scrive più a mano: `make model` lo genera da `moloch360.inp`. La griglia si scrive
quindi una volta sola. Lo script controlla che (NLON-2) sia multiplo di NPROCSX e (NLAT-2) di NPROCSY.

**`postmoloch.inp`** resta separato, e lo leggono postmoloch e convert_shf_to_grib2 nella cartella di
lavoro; premoloch e moloch vi cercano `moloch360.inp`. Rispetto alla distribuzione ISAC:

- `grib_sample.inp` non serve più. Il file campione GRIB2 è quello dell'installazione di ecCodes, che
  postmoloch chiede per nome (`regular_ll_sfc_grib2`): ecCodes sa dove sono i propri campioni, quindi non
  c'è nessun percorso da scrivere. Per usare un'altra cartella di campioni c'è la variabile d'ambiente
  `ECCODES_SAMPLES_PATH` di ecCodes.
- `OUTPUT_FORMAT_ZARR = .T.` fa scrivere a postmoloch i campi anche per un archivio Zarr (vedi sotto).

## Uscita diretta in Zarr

Con `OUTPUT_FORMAT_ZARR = .T.` in `&POSTP`, postmoloch scrive ogni campo sulla griglia orizzontale anche
come blocco Zarr già compresso, nella cartella `zarr_parts/` del postprocessing: una sottocartella per
scadenza, con i blocchi e un indice. Nomi, unità e livelli sono quelli che ecCodes dà al messaggio GRIB2
dello stesso campo, quindi le variabili si chiamano come negli archivi fatti da `grib2zarr.py`.

Ogni scadenza è postprocessata da un processo diverso, quindi l'archivio si completa alla fine:
`zarr_viewer/parts2zarr.py CARTELLA_PARTI [CARTELLA_WWW] [ETICHETTA]` collega i blocchi, scrive i metadati
(dimensioni, intervalli dei valori, `.zmetadata`), calcola la pioggia cumulata e aggiorna `stores.json`.
Richiede pochi secondi e solo Python 3: né ecCodes né l'ambiente Python del visualizzatore.
`zarr_job.sh` lo usa da solo quando trova `zarr_parts/`; altrimenti converte i GRIB2 come prima.

`OUTPUT_FORMAT_GRIB2` e `OUTPUT_FORMAT_ZARR` sono indipendenti: se ne può tenere uno solo o entrambi.
I valori nello Zarr diretto sono quelli a 32 bit del postprocessing, senza l'arrotondamento a 16 bit dei
GRIB2; per questo i blocchi occupano circa una volta e mezza i GRIB2. Sezioni verticali e campi statici
restano solo in GRIB2. Come per `grib2zarr.py`, serve una griglia non ruotata.

## Wizard e visualizzatore

`zarr_viewer/serve.sh` avvia il server; `zarr_viewer/www/wizard` è un collegamento a `domain_wizard/www`,
quindi lo stesso server serve anche il wizard. Le cartelle che il wizard propone sono quelle di
`moloch360.conf`. La pagina del wizard mostra ancora l'anteprima dei file con i nomi della distribuzione
ISAC (`premoloch.inp`, `dimensions.inc`): quello che conta è ciò che scrive `make_domain.sh`. I dettagli
sono in `domain_wizard/README_it.md` e `zarr_viewer/README_it.md`.

## Modifiche ai sorgenti ISAC

Pochi punti, tutti segnati nel codice con il commento `moloch360`; il dettaglio è in
`doc/modifiche_sorgenti_isac.diff`.

| File | Modifica |
|---|---|
| `src/moloch/premoloch.F90` | legge `&PARAM_PREMOLOCH` da `moloch360.inp` |
| `src/moloch/moloch.F90` | legge `&MODEL` da `moloch360.inp` |
| `src/moloch/postmoloch.F90` | nuova opzione `OUTPUT_FORMAT_ZARR` in `&POSTP` |
| `src/common/write_grib2_data.F90` | campione GRIB2 chiesto a ecCodes per nome, senza `grib_sample.inp`; scrittura delle parti Zarr |
| `src/common/convert_shf_to_grib2.F90` | non legge più `grib_sample.inp` |
| `src/common/write_zarr_part.F90` | file nuovo: blocchi Zarr compressi con zlib e indice di ogni scadenza |

File della distribuzione ISAC lasciati fuori: `moloch_shf_w.F90` (variante non compilata da nessun
Makefile), `radiat_param.F90` (serve solo senza ecRad; qui il modello si compila sempre con ecRad),
`def_soil_old_antarctic.F90`, i programmi di filtro GRIB2 e tutto ciò che riguarda BOLAM e GLOBO.

## Licenze

I sorgenti MOLOCH sono distribuiti da CNR-ISAC con licenza GNU AGPL versione 3 (file `LICENSE`); questo
pacchetto, che li contiene e li modifica, è distribuito con la stessa licenza. ecRad ha le proprie
licenze, in `src/ecrad_1p6p1_isac/` (`LICENSE`, `NOTICE`, `COPYING`).
