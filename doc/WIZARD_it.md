# moloch360 – il wizard

Altre lingue: [English](WIZARD.md) · [français](WIZARD_fr.md)

Il wizard è una pagina web con quattro tab che copre installazione, domini, corse e risultati. Fa le stesse
cose di `install.sh`, di `script/make_domain.sh` e del `main.sh` di un dominio, che restano disponibili dal
terminale.

## Avvio

```
./wizard.sh              # porta 8770; un'altra porta: ./wizard.sh 8780
```

Lo script stampa l'indirizzo da aprire, per esempio `http://localhost:8770/wizard/?key=3f9c…`, e il comando
ssh da usare da un altro computer. Gli basta Python 3; non va installato nulla prima.

Il wizard è pensato per chi installa il pacchetto. Il server risponde solo sulla macchina stessa
(127.0.0.1), e l'indirizzo finisce con una chiave creata a ogni avvio: senza la chiave le pagine si leggono
ma non si può salvare, compilare o lanciare nulla, così gli altri utenti della stessa macchina non possono
usare il vostro wizard. Tutto quello che il wizard lancia gira con il vostro utente. Il server si ferma con
Ctrl-C.

## I quattro tab

| Tab | Che cosa fa |
|---|---|
| 1. Cartelle e strumenti | mostra compilatore, ambiente, ecCodes e le cartelle dei dati e di lavoro, ognuna con l'esito del suo controllo (OK, attenzione, errore e il motivo); i valori si possono cambiare e vengono salvati in `config/moloch360.conf`. Due pulsanti compilano ecRad e i programmi e mostrano OK quando hanno finito |
| 2. Dominio | il wizard dei domini: parte dal dominio di prova `sahel_4km`; si può caricare un dominio esistente di `domain/`; il riquadro delle opzioni fisiche contiene i valori del gruppo `&model` che non riguardano la singola corsa; sotto la mappa, “Creare il dominio” scrive i suoi file; nel riquadro “Compilare il modello” si sceglie un dominio e se ne compila il modello |
| 3. Corsa | una corsa su un dominio: sorgente dei dati di ingresso (GFS scaricato automaticamente, oppure file già presenti in una cartella), data e ora, durata e gli altri valori di `&model` propri di una corsa, formati di uscita (GRIB2, Zarr), poi il lancio e lo stato dei job Slurm |
| 4. Visualizzatore | il visualizzatore delle previsioni |

Note:

- **Tab 1.** Se non c'è ancora una configurazione, la pagina propone quello che trova sul sistema; le
  cartelle dei dati vanno indicate. Compilatore e MPI vengono controllati eseguendo davvero `ENV_SETUP`.
- **Tab 2.** I valori tenuti fuori dalle opzioni fisiche, perché si danno per ogni corsa nel tab 3, sono
  `hrun`, `hist`, `hist_full_res`, `hbound`, `hdiag`, `mswshf`, `mhfr`, `hrst`, `hback`, `hspray`. Le
  opzioni si possono anche salvare in un dominio esistente senza ricompilare.
- **Tab 3.** I valori della corsa e i formati di uscita vengono scritti nella copia dei file di input della
  corsa (`run/NOME_YYYYMMDDHH/config/`); i file del dominio non vengono modificati. I campi in uscita sono
  quelli attivi in `config/postmoloch.inp` del dominio: la pagina li elenca, per cambiarli si modifica quel
  file. Si prepara una sola corsa alla volta; per una serie di corse c'è `scripts/campaign.sh` del dominio.
- **Tab 4.** Per convertire i GRIB2 e per disegnare i livelli geografici il visualizzatore ha bisogno del suo
  ambiente Python (`zarr_viewer/README_it.md`); senza, le previsioni si vedono senza coste e confini.

## File

| File | A che cosa serve |
|---|---|
| `wizard.sh` | avvia il server e stampa l'indirizzo con la chiave |
| `domain_wizard/www/index.html` | la pagina con i quattro tab |
| `domain_wizard/www/setup.html`, `domain.html`, `run.html` | le pagine dei tab 1, 2 e 3 (il tab 4 è `zarr_viewer/www/index.html`) |
| `domain_wizard/www/common.js`, `common.css` | funzioni e stile comuni alle pagine |
| `domain_wizard/wizard_api.py` | parte server: controlla ogni richiesta e lancia `make`, `make_domain.sh`, `main.sh` |
| `configure.py` | i controlli della configurazione, in comune con la configurazione guidata da terminale |
