# moloch360 – the wizard

Other languages: [français](WIZARD_fr.md) · [italiano](WIZARD_it.md)

The wizard is a web page with four tabs that covers installation, domains, runs and results. It does the same
things as `install.sh`, `script/make_domain.sh` and the `main.sh` of a domain, which remain available from
the terminal.

## Starting it

```
./wizard.sh              # port 8770; another port: ./wizard.sh 8780
```

The script prints the address to open, for example `http://localhost:8770/wizard/?key=3f9c…`, and the ssh
command to use from another computer. It needs only Python 3; nothing has to be installed first.

The wizard is meant for the person who installs the package. The server answers only on the machine itself
(127.0.0.1), and the address ends with a key created at every start: without the key the pages can be read
but nothing can be saved, built or launched, so other users of the same machine cannot use your wizard.
Everything the wizard launches runs with your user. Stop the server with Ctrl-C.

## The four tabs

| Tab | What it does |
|---|---|
| 1. Dirs & Tools | shows compiler, environment, ecCodes and the data and working directories, each with the result of its check (OK, attention, error and the reason); the values can be changed and are saved in `config/moloch360.conf`. Two buttons build ecRad and the programs and show OK when they are done |
| 2. Domain | the domain wizard: it starts from the test domain `sahel_4km`; an existing domain of `domain/` can be loaded; the card of the physical options holds the values of the group `&model` that do not belong to a single run; under the map, “Create the domain” writes its files; in the card “Build the model” a domain is chosen and its model is built |
| 3. Run | one run on a domain: source of the input data (GFS downloaded automatically, or files already in a directory), date and hour, length and the other values of `&model` that belong to a run, output formats (GRIB2, Zarr), then the launch and the state of the Slurm jobs |
| 4. Viewer | the viewer of the forecasts |

Notes:

- **Tab 1.** With no configuration yet, the page proposes what it finds on the system; the data directories
  are yours to give. The compiler and MPI are checked by really running `ENV_SETUP`.
- **Tab 2.** The values kept out of the physical options, because they are set for each run in tab 3, are
  `hrun`, `hist`, `hist_full_res`, `hbound`, `hdiag`, `mswshf`, `mhfr`, `hrst`, `hback`, `hspray`. The
  options can also be saved in an existing domain without building again.
- **Tab 3.** The values of the run and the output formats are written in the copy of the input files of the
  run (`run/NAME_YYYYMMDDHH/config/`); the files of the domain are not changed. The output fields are those
  switched on in `config/postmoloch.inp` of the domain: the page lists them, to change them edit that file.
  Only one run is prepared at a time; for a series of runs use `scripts/campaign.sh` of the domain.
- **Tab 4.** To convert GRIB2 files and to draw the geographic layers the viewer needs its Python
  environment (`zarr_viewer/README.md`); without it the forecasts are shown without coasts and borders.

## Files

| File | Purpose |
|---|---|
| `wizard.sh` | starts the server and prints the address with the key |
| `domain_wizard/www/index.html` | the page with the four tabs |
| `domain_wizard/www/setup.html`, `domain.html`, `run.html` | the pages of tabs 1, 2 and 3 (tab 4 is `zarr_viewer/www/index.html`) |
| `domain_wizard/www/common.js`, `common.css` | functions and style shared by the pages |
| `domain_wizard/wizard_api.py` | server side: checks every request and runs `make`, `make_domain.sh`, `main.sh` |
| `configure.py` | the checks of the configuration, shared with the guided configuration from the terminal |
