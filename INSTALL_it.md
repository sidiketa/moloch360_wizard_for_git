# moloch360 – installazione

Altre lingue: [English](INSTALL.md) · [français](INSTALL_fr.md)

Questa pagina porta dal pacchetto appena scaricato alla prima previsione. Dopo i prerequisiti ci sono
**due percorsi che fanno le stesse cose**: se ne sceglie uno.

| | Percorso | Per chi |
|---|---|---|
| **0** | [Prerequisiti](#0-prerequisiti) | tutti |
| **1** | [Con il wizard](#1-percorso-con-il-wizard), nel browser | chi preferisce una pagina con i controlli a vista |
| **2** | [Dal terminale](#2-percorso-dal-terminale-bash-o-python), con bash o Python | chi lavora senza browser, o vuole un'installazione automatica |

I due percorsi scrivono gli stessi file (`config/moloch360.conf`, `build/`, `domain/`): si può cominciare con
uno e continuare con l'altro. La guida con ogni passo fatto a mano è
[doc/INSTALLATION_it.md](doc/INSTALLATION_it.md); quella del wizard è [doc/WIZARD_it.md](doc/WIZARD_it.md).

---

## 0. Prerequisiti

**Già presenti sulla macchina:**

| Che cosa | Note |
|---|---|
| Compilatore Fortran con MPI | provato: ifort 19.0.3 con OpenMPI 4.0.3; gfortran 10 o successivo ha le opzioni pronte ma non è provato |
| GNU make, bash 4, awk, zlib | di norma già nel sistema |
| Python 3.6 o successivo | wizard, archivi Zarr, `install.py`; non serve a `install.sh` |
| `js` (shell SpiderMonkey) | serve per creare un dominio; su CentOS 7 è il pacchetto `js` |
| `curl` e `wgrib2` | scarico e ritaglio dei dati GFS |
| Slurm | modello, postprocessing e Zarr girano come job |

**Da procurarsi**, perché non sono nel pacchetto. Possono stare ovunque: le cartelle si indicano durante
l'installazione.

| Che cosa | Dimensione | Note |
|---|---|---|
| ecCodes con l'interfaccia Fortran | – | compilato con lo stesso compilatore Fortran; provato: 2.31.0. Come compilarlo: [doc/INSTALLATION_it.md](doc/INSTALLATION_it.md), passo 2 |
| Dati statici globali per premoloch | circa 46 GB | orografia, suolo, vegetazione; una sola cartella |
| Climatologie di ecRad | circa 1,1 GB | due file, da https://www.isac.cnr.it/dinamica/geo_dataset/ |
| Una cartella per i dati iniziali | vuota | bisogna poterci scrivere; i GFS vengono scaricati lì |

**Il pacchetto:**

```
git clone <indirizzo> moloch360
cd moloch360
```

---

## 1. Percorso con il wizard

```
./wizard.sh
```

Lo script stampa l'indirizzo da aprire nel browser, che finisce con `?key=...`, e il comando ssh da usare se
il browser è su un altro computer. Gli basta Python 3. La chiave cambia a ogni avvio: senza, le pagine si
leggono ma non si può salvare né lanciare nulla.

Si seguono i tab in ordine:

| Tab | Che cosa fare | Durata |
|---|---|---|
| **1. Cartelle e strumenti** | completare i valori: compilatore e ambiente sono proposti, le cartelle dei dati vanno scritte. Premere "Controllare e salvare" finché ogni riga è OK, poi "Compilare ecRad e i programmi" | circa 4 minuti |
| **2. Dominio** | lasciare il dominio di prova `sahel_4km` o modificarlo; scegliere nodi, core e partizione del proprio cluster; controllare le opzioni fisiche. Premere "Creare il dominio" sotto la mappa, poi "Compilare" nel riquadro "Compilare il modello" | circa 1 minuto |
| **3. Corsa** | scegliere dominio, data e ora dell'analisi GFS, durata e formati di uscita (GRIB2, Zarr); premere "Lanciare la corsa". La pagina mostra lo stato dei tre job | dipende dal dominio |
| **4. Visualizzatore** | guardare il risultato | – |

Il server si ferma con Ctrl-C; si può riavviare in qualsiasi momento, quello che è fatto resta.

---

## 2. Percorso dal terminale (bash o Python)

```
./install.sh              # oppure: python3 install.py
```

I due script fanno la stessa cosa: a `install.sh` basta bash 4, a `install.py` serve Python 3. Fanno le
domande in inglese, francese o italiano (`--lang en|fr|it`; se non indicata, la lingua del sistema), in
quattro passi, saltando quelli già fatti:

| Passo | Che cosa succede | Durata |
|---|---|---|
| 1. Configurazione | cerca compilatori, MPI, ecCodes e gli altri programmi e propone quello che trova; chiede le cartelle dei dati; scrive `config/moloch360.conf` | pochi minuti |
| 2. ecRad | `make ecrad` | circa 2 minuti |
| 3. Programmi | `make tools`: premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram | circa 1 minuto e mezzo |
| 4. Dominio di prova | propone `sahel_4km` (646 × 458 × 60 punti, 4 km su Niger e Burkina Faso) con nodi e core della partizione Slurm che trova; lo si crea così com'è, si cambiano i valori, oppure si salta. Qui viene compilato anche il modello | circa 1 minuto |

Come rispondere: Invio accetta la proposta mostrata tra `[parentesi]`; scrivere un altro valore per
cambiarla; scrivere `-` per lasciare vuoto un valore. Se una compilazione fallisce, lo script mostra le
ultime righe del registro e la causa più probabile: si corregge `config/moloch360.conf` (o si lancia
`./configure.sh`) e si rilancia `./install.sh`.

Poi la prima previsione, di 6 ore:

```
domain/sahel_4km/scripts/main.sh YYYYMMDDHH 6
```

con data e ora di un'analisi GFS degli ultimi giorni, per esempio `2026120100`. Lo script scarica i GFS,
esegue premoloch e mette in coda tre job Slurm (modello, postprocessing, Zarr), che si seguono con
`squeue -u $USER`.

Senza domande, per un'installazione automatica: `./install.sh --yes` dopo aver scritto a mano
`config/moloch360.conf` (copiando `config/moloch360.conf.example`).

---

## Che cosa c'è alla fine (in entrambi i percorsi)

| Dove | Che cosa |
|---|---|
| `config/moloch360.conf` | la propria configurazione; l'unico file con le cartelle |
| `build/bin/` | i programmi e il modello |
| `domain/sahel_4km/` | il dominio: `config/` (file di input), `bin/` (eseguibili), `scripts/` (lancio), `log/` (registri) |
| `run/sahel_4km_YYYYMMDDHH/` | la corsa |
| `zarr_viewer/www/data/` | gli archivi Zarr mostrati dal visualizzatore |

`build/`, `domain/`, `run/` e `config/moloch360.conf` non sono in git.

Prima di una previsione vera, controllare le opzioni fisiche del dominio (tab "Dominio", oppure il gruppo
`&model` di `domain/sahel_4km/config/moloch360.inp`): passo di tempo, schema di convezione.

## Facoltativo: ambiente Python del visualizzatore

Serve per convertire a mano dei GRIB2 e per i livelli geografici di dettaglio (strade, confini
amministrativi interni). Senza, il visualizzatore funziona lo stesso, con la carta del mondo del wizard.

```
cd zarr_viewer
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh
```

## Quando qualcosa va storto

| Messaggio o sintomo | Causa e rimedio |
|---|---|
| `config/moloch360.conf non trovato` | manca la configurazione: tab 1 del wizard, oppure `./install.sh` |
| `ifort: command not found`, `mpif90: command not found` | `ENV_SETUP` della configurazione non carica compilatore e MPI |
| errori su `eccodes.mod` o `-leccodes` | `ECCODES` sbagliato, oppure ecCodes compilato con un altro compilatore |
| `js: command not found` alla creazione di un dominio | manca la shell SpiderMonkey; un altro nome si indica con `JS_SHELL=nome` |
| nel wizard non si riesce a salvare o lanciare | l'indirizzo è senza chiave: aprire quello stampato da `wizard.sh` |
| un dominio non si può scegliere nel tab "Corsa" | non è ancora compilato: tab "Dominio", riquadro "Compilare il modello" |
| il job del modello si ferma subito | il job chiede un numero di processi diverso da quello dell'eseguibile: rifare il dominio |

L'elenco completo è in fondo a [doc/INSTALLATION_it.md](doc/INSTALLATION_it.md).
