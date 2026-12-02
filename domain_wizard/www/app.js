/* MOLOCH domain wizard - interfaccia. JavaScript ES5 (si prova con la shell "js" del server: vedi test_app.js).
   I calcoli sono in core.js (oggetto MW). */
(function () {
  "use strict";
  function $(id) { return document.getElementById(id); }

  /* ------------------------------------------------------------------ testi */
  var T = {
    fr: {s_create: "Créer le domaine", create: "Créer le domaine", create_note: "Écrit les fichiers d'entrée et les scripts du domaine, avec la grille, les processeurs et les options physiques de cette page. Le modèle se compile ensuite, dans le cadre « Compiler le modèle ».", s_build: "Compiler le modèle", build: "Compiler", buildsel: "Domaine à compiler", force: "recompiler même si l'exécutable existe déjà", build_note: "Compile le modèle pour la grille et les processus du domaine choisi (quelques minutes). Un domaine doit être compilé avant de pouvoir lancer une prévision.", cr_ok: "domaine créé : le compiler maintenant dans le cadre « Compiler le modèle »", cr_running: "création en cours…", todo: "à compiler", done: "compilé", bd_nodomain: "domaine introuvable",
         s_imp: "Domaine existant", exist: "Domaines dans le répertoire des domaines", s_phys: "Options physiques du modèle (groupe &model)", phys_note: "Valeurs écrites dans moloch360.inp du domaine. La durée, les sorties et les autres valeurs propres à une prévision se donnent dans l'onglet « Prévision ». Les descriptions (en anglais) sont celles des commentaires de moloch360.inp.", nodesc: "pas de description dans moloch360.inp", phys_save: "Enregistrer les options dans le domaine existant (sans recompiler)", phys_saved: "Options enregistrées.", phys_fail: "Non enregistré : le domaine n'existe pas encore, ou une valeur n'est pas valide.", no_domains: "aucun domaine pour l'instant", dom_fail: "Domaine introuvable.", bd_noconf: "la configuration manque : la faire dans l'onglet « Répertoires et outils »", bd_key: "la clé manque ou est fausse : ouvrir l'adresse affichée par wizard.sh",
         d_edit: "Modifier la liste des répertoires", de_help: "Un répertoire par ligne ; le premier est celui par défaut. Les répertoires doivent exister sur le serveur (sauf celui des prévisions, qui peut commencer par $HOME).", de_key: "Clé d'administration (fichier wizard_admin.key sur le serveur)", de_save: "Enregistrer", de_cancel: "Annuler", de_ok: "Liste enregistrée.", de_badkey: "Clé non valide.", de_disabled: "Modification désactivée : le fichier wizard_admin.key manque sur le serveur.", de_noapi: "Le serveur n'accepte pas la commande.", de_empty: "il faut au moins un répertoire", de_syntax: "chemin non valide (chemin absolu, lettres, chiffres, _ . - /)", de_notfound: "répertoire introuvable sur le serveur", de_nosrc: "ce ne sont pas les sources du modèle (Makefile, sources/moloch/dimensions_sample.inc)",
         resmode: "Résolution donnée par", rm_dlat: "DLAT (degrés)", rm_km: "Résolution en km", s_dirs: "Répertoires", d_src: "Sources du modèle", d_domain: "Répertoire des domaines", d_geo: "Données statiques (premoloch)", d_gfs: "Données GFS (un sous-répertoire YYYYMMDDHH par prévision)", d_runs: "Répertoire des prévisions (main.sh)", d_viewer: "Visualiseur (archives Zarr)", d_note: "Les répertoires proposés sont ceux de la liste wizard_dirs.json sur le serveur : pour en ajouter un, modifier ce fichier.", bd_dirs: "répertoire non autorisé par le serveur (wizard_dirs.json)",
         title: "Assistant de domaine MOLOCH", sub: "Choisir le domaine, la résolution et les processeurs : le nombre de points est ajusté à la règle de MOLOCH.",
         s_dom: "Domaine", s_grid: "Grille", s_cpu: "Processeurs", s_res: "Résultat", s_files: "À copier dans les fichiers",
         gridtype: "Type de grille", g_reg: "non tournée (X0 = Y0 = 0)", g_rot: "tournée, centrée sur le domaine",
         clon: "Longitude du centre (°)", clat: "Latitude du centre (°)", reskm: "Résolution (km)", dlat: "DLAT (°)", dlon: "DLON (°)",
         nlon: "Points voulus, ouest–est", nlat: "Points voulus, sud–nord", wkm: "Largeur (km)", hkm: "Hauteur (km)", nlev: "Niveaux (NLEV)", nlevg: "Niveaux du sol (NLEVG)",
         nodes: "Nœuds", cpn: "Cœurs par nœud", tasks: "Processus MPI", allcores: "tous les cœurs", decomp: "Décomposition (nprocsx × nprocsy)", auto: "automatique",
         mode: "Ajustement des points", m_nearest: "au plus proche", m_up: "vers le haut", m_down: "vers le bas", hrun: "Durée de la prévision (h)", partition: "Partition Slurm",
         fit: "Cadrer le domaine", world: "Monde", load: "Charger", copy: "Copier", copied: "Copié", save: "Télécharger",
         imp_hint: "Coller ici le bloc &PARAM_PREMOLOCH d'un premoloch.inp.", imp_bad: "Paramètres introuvables : il faut NLON, NLAT, DLON, DLAT, X0, Y0, ALON0, ALAT0.",
         imp_shift: "Grille tournée non centrée sur le centre de rotation : le domaine a été recentré.",
         r_points: "Points de la grille", r_wanted: "voulus", r_decomp: "Décomposition", r_sub: "Points par sous-domaine", r_pernode: "Processus par nœud",
         r_size: "Étendue", r_cell: "Maille", r_corner: "Coins (SO → NE)", r_total: "Points au total", r_dt: "Pas de temps indicatif (dtstep)", r_time: "Durée de calcul indicative",
         domname: "Nom du domaine", bcmd: "Ou en ligne de commande sur le serveur :", bd_dir: "Répertoire", bd_none: "pas encore créé", bd_running: "compilation en cours…", bd_ok: "terminé : exécutables et fichiers prêts", bd_failed: "échec, voir le journal", bd_busy: "une autre compilation est en cours, réessayer plus tard", bd_noapi: "le serveur n'accepte pas la commande : utiliser la ligne de commande ci-dessous", bd_name: "nom non valide (lettres, chiffres, _ . -)", bd_over: "Ce domaine existe déjà : réécrire les fichiers et recompiler si nécessaire ?", b_nodes: "nœuds", b_cores: "cœurs", b_used: "processus MPI utilisés", b_dec: "décomposition", b_sub: "points par processus", r_exe: "Exécutable", w_changed: "Le nombre de points a été ajusté : (N − 2) / processus doit être un nombre entier et pair dans chaque direction.",
         w_oversub: "Plus de processus que de cœurs disponibles (nœuds × cœurs par nœud).", w_nodes: "Ces processus tiennent sur moins de nœuds.",
         w_small: "Sous-domaines de moins de 16 points : peu de travail par processus, la communication domine.",
         w_origin: "Centre à moins de 0,01° de (0°, 0°) : MOLOCH lit une grille non tournée.",
         est: "Valeurs indicatives, calculées à partir de la prévision de référence de Niamey (342 × 338 × 60, 4 km, dtstep 45 s, 80 processus : 48 h en 1056 s).",
         next: "La grille et la décomposition sont fixées à la compilation : après avoir changé dimensions.inc il faut recompiler moloch ; premoloch et le job Slurm utilisent les mêmes valeurs.",
         hint: "Glisser le domaine pour le déplacer, un coin pour le redimensionner, la carte pour se déplacer ; molette pour zoomer.",
         cursor: "Curseur", min: "min", h: "h", s: "s", km: "km", pts: "points"},
    it: {s_create: "Creare il dominio", create: "Creare il dominio", create_note: "Scrive i file di input e gli script del dominio, con la griglia, i processori e le opzioni fisiche di questa pagina. Il modello si compila dopo, nel riquadro “Compilare il modello”.", s_build: "Compilare il modello", build: "Compilare", buildsel: "Dominio da compilare", force: "ricompilare anche se l'eseguibile c'è già", build_note: "Compila il modello per la griglia e i processi del dominio scelto (alcuni minuti). Un dominio va compilato prima di poter lanciare una corsa.", cr_ok: "dominio creato: ora compilarlo nel riquadro “Compilare il modello”", cr_running: "creazione in corso…", todo: "da compilare", done: "compilato", bd_nodomain: "dominio non trovato",
         s_imp: "Dominio esistente", exist: "Domini nella cartella dei domini", s_phys: "Opzioni fisiche del modello (gruppo &model)", phys_note: "Valori scritti nel moloch360.inp del dominio. Durata, uscite e gli altri valori propri di una corsa si danno nel tab “Corsa”. Le descrizioni (in inglese) sono quelle dei commenti di moloch360.inp.", nodesc: "nessuna descrizione in moloch360.inp", phys_save: "Salvare le opzioni nel dominio esistente (senza ricompilare)", phys_saved: "Opzioni salvate.", phys_fail: "Non salvato: il dominio non esiste ancora, oppure un valore non è valido.", no_domains: "nessun dominio per ora", dom_fail: "Dominio non trovato.", bd_noconf: "manca la configurazione: farla nel tab “Cartelle e strumenti”", bd_key: "la chiave manca o è sbagliata: aprire l'indirizzo stampato da wizard.sh",
         d_edit: "Modificare l'elenco delle cartelle", de_help: "Una cartella per riga; la prima è quella predefinita. Le cartelle devono esistere sul server (tranne quella delle corse, che può cominciare con $HOME).", de_key: "Chiave di amministrazione (file wizard_admin.key sul server)", de_save: "Salvare", de_cancel: "Annullare", de_ok: "Elenco salvato.", de_badkey: "Chiave non valida.", de_disabled: "Modifica disattivata: sul server manca il file wizard_admin.key.", de_noapi: "Il server non accetta il comando.", de_empty: "serve almeno una cartella", de_syntax: "percorso non valido (percorso assoluto, lettere, cifre, _ . - /)", de_notfound: "cartella non trovata sul server", de_nosrc: "non sono i sorgenti del modello (Makefile, sources/moloch/dimensions_sample.inc)",
         resmode: "Risoluzione data con", rm_dlat: "DLAT (gradi)", rm_km: "Risoluzione in km", s_dirs: "Cartelle", d_src: "Sorgenti del modello", d_domain: "Cartella dei domini", d_geo: "Dati statici (premoloch)", d_gfs: "Dati GFS (una sottocartella YYYYMMDDHH per corsa)", d_runs: "Cartella delle corse (main.sh)", d_viewer: "Visualizzatore (archivi Zarr)", d_note: "Le cartelle proposte sono quelle dell'elenco wizard_dirs.json sul server: per aggiungerne una, modificare quel file.", bd_dirs: "cartella non ammessa dal server (wizard_dirs.json)",
         title: "Wizard del dominio MOLOCH", sub: "Scegliere dominio, risoluzione e processori: il numero di punti viene aggiustato alla regola di MOLOCH.",
         s_dom: "Dominio", s_grid: "Griglia", s_cpu: "Processori", s_res: "Risultato", s_files: "Da copiare nei file",
         gridtype: "Tipo di griglia", g_reg: "non ruotata (X0 = Y0 = 0)", g_rot: "ruotata, centrata sul dominio",
         clon: "Longitudine del centro (°)", clat: "Latitudine del centro (°)", reskm: "Risoluzione (km)", dlat: "DLAT (°)", dlon: "DLON (°)",
         nlon: "Punti voluti, ovest–est", nlat: "Punti voluti, sud–nord", wkm: "Larghezza (km)", hkm: "Altezza (km)", nlev: "Livelli (NLEV)", nlevg: "Livelli di suolo (NLEVG)",
         nodes: "Nodi", cpn: "Core per nodo", tasks: "Processi MPI", allcores: "tutti i core", decomp: "Decomposizione (nprocsx × nprocsy)", auto: "automatica",
         mode: "Aggiustamento dei punti", m_nearest: "al più vicino", m_up: "verso l'alto", m_down: "verso il basso", hrun: "Durata della previsione (h)", partition: "Partizione Slurm",
         fit: "Inquadrare il dominio", world: "Mondo", load: "Caricare", copy: "Copiare", copied: "Copiato", save: "Scaricare",
         imp_hint: "Incollare qui il blocco &PARAM_PREMOLOCH di un premoloch.inp.", imp_bad: "Parametri non trovati: servono NLON, NLAT, DLON, DLAT, X0, Y0, ALON0, ALAT0.",
         imp_shift: "Griglia ruotata non centrata sul centro di rotazione: il dominio è stato ricentrato.",
         r_points: "Punti della griglia", r_wanted: "voluti", r_decomp: "Decomposizione", r_sub: "Punti per sottodominio", r_pernode: "Processi per nodo",
         r_size: "Estensione", r_cell: "Maglia", r_corner: "Angoli (SO → NE)", r_total: "Punti in totale", r_dt: "Passo di tempo indicativo (dtstep)", r_time: "Tempo di calcolo indicativo",
         domname: "Nome del dominio", bcmd: "Oppure da riga di comando sul server:", bd_dir: "Cartella", bd_none: "non ancora creata", bd_running: "compilazione in corso…", bd_ok: "finito: eseguibili e file pronti", bd_failed: "fallito, vedere il registro", bd_busy: "un'altra compilazione è in corso, riprovare più tardi", bd_noapi: "il server non accetta il comando: usare la riga di comando qui sotto", bd_name: "nome non valido (lettere, cifre, _ . -)", bd_over: "Questo dominio esiste già: riscrivere i file e ricompilare se serve?", b_nodes: "nodi", b_cores: "core", b_used: "processi MPI usati", b_dec: "decomposizione", b_sub: "punti per processo", r_exe: "Eseguibile", w_changed: "Il numero di punti è stato aggiustato: (N − 2) / processi deve essere un numero intero e pari in ogni direzione.",
         w_oversub: "Più processi dei core disponibili (nodi × core per nodo).", w_nodes: "Questi processi stanno su meno nodi.",
         w_small: "Sottodomini con meno di 16 punti: poco lavoro per processo, domina la comunicazione.",
         w_origin: "Centro a meno di 0,01° da (0°, 0°): MOLOCH legge una griglia non ruotata.",
         est: "Valori indicativi, scalati dalla corsa di riferimento di Niamey (342 × 338 × 60, 4 km, dtstep 45 s, 80 processi: 48 h in 1056 s).",
         next: "Griglia e decomposizione sono fissate alla compilazione: dopo aver cambiato dimensions.inc bisogna ricompilare moloch; premoloch e il job Slurm usano gli stessi valori.",
         hint: "Trascinare il dominio per spostarlo, un angolo per ridimensionarlo, la mappa per muoversi; rotella per lo zoom.",
         cursor: "Cursore", min: "min", h: "h", s: "s", km: "km", pts: "punti"},
    en: {s_create: "Create the domain", create: "Create the domain", create_note: "It writes the input files and the scripts of the domain, with the grid, the processors and the physical options of this page. The model is built afterwards, in the card “Build the model”.", s_build: "Build the model", build: "Build", buildsel: "Domain to build", force: "build again even if the executable is already there", build_note: "It builds the model for the grid and the processes of the chosen domain (a few minutes). A domain must be built before a run can be launched.", cr_ok: "domain created: now build it in the card “Build the model”", cr_running: "creating…", todo: "to be built", done: "built", bd_nodomain: "domain not found",
         s_imp: "Existing domain", exist: "Domains in the directory of the domains", s_phys: "Physical options of the model (group &model)", phys_note: "Values written in the moloch360.inp of the domain. Length, outputs and the other values of a single run are given in the tab “Run”. The descriptions are those of the comments of moloch360.inp.", nodesc: "no description in moloch360.inp", phys_save: "Save the options in the existing domain (no rebuild)", phys_saved: "Options saved.", phys_fail: "Not saved: the domain does not exist yet, or a value is not valid.", no_domains: "no domain yet", dom_fail: "Domain not found.", bd_noconf: "the configuration is missing: do it in the tab “Dirs & Tools”", bd_key: "the key is missing or wrong: open the address printed by wizard.sh",
         d_edit: "Edit the list of directories", de_help: "One directory per line; the first one is the default. The directories must exist on the server (except the one of the runs, which may start with $HOME).", de_key: "Administration key (file wizard_admin.key on the server)", de_save: "Save", de_cancel: "Cancel", de_ok: "List saved.", de_badkey: "Invalid key.", de_disabled: "Editing is disabled: the file wizard_admin.key is missing on the server.", de_noapi: "The server does not accept the command.", de_empty: "at least one directory is needed", de_syntax: "invalid path (absolute path, letters, digits, _ . - /)", de_notfound: "directory not found on the server", de_nosrc: "these are not the model sources (Makefile, sources/moloch/dimensions_sample.inc)",
         resmode: "Resolution given as", rm_dlat: "DLAT (degrees)", rm_km: "Resolution in km", s_dirs: "Directories", d_src: "Model sources", d_domain: "Directory of the domains", d_geo: "Static data (premoloch)", d_gfs: "GFS data (one subdirectory YYYYMMDDHH per run)", d_runs: "Directory of the runs (main.sh)", d_viewer: "Viewer (Zarr stores)", d_note: "The directories offered are those in the list wizard_dirs.json on the server: to add one, edit that file.", bd_dirs: "directory not allowed by the server (wizard_dirs.json)",
         title: "MOLOCH domain wizard", sub: "Choose the domain, the resolution and the processors: the number of points is adjusted to the MOLOCH rule.",
         s_dom: "Domain", s_grid: "Grid", s_cpu: "Processors", s_res: "Result", s_files: "To copy into the files",
         gridtype: "Grid type", g_reg: "not rotated (X0 = Y0 = 0)", g_rot: "rotated, centred on the domain",
         clon: "Centre longitude (°)", clat: "Centre latitude (°)", reskm: "Resolution (km)", dlat: "DLAT (°)", dlon: "DLON (°)",
         nlon: "Wanted points, west–east", nlat: "Wanted points, south–north", wkm: "Width (km)", hkm: "Height (km)", nlev: "Levels (NLEV)", nlevg: "Soil levels (NLEVG)",
         nodes: "Nodes", cpn: "Cores per node", tasks: "MPI processes", allcores: "all the cores", decomp: "Decomposition (nprocsx × nprocsy)", auto: "automatic",
         mode: "Adjustment of the points", m_nearest: "to the nearest", m_up: "upwards", m_down: "downwards", hrun: "Forecast length (h)", partition: "Slurm partition",
         fit: "Frame the domain", world: "World", load: "Load", copy: "Copy", copied: "Copied", save: "Download",
         imp_hint: "Paste here the &PARAM_PREMOLOCH block of a premoloch.inp.", imp_bad: "Parameters not found: NLON, NLAT, DLON, DLAT, X0, Y0, ALON0, ALAT0 are needed.",
         imp_shift: "Rotated grid not centred on the centre of rotation: the domain has been recentred.",
         r_points: "Grid points", r_wanted: "wanted", r_decomp: "Decomposition", r_sub: "Points per subdomain", r_pernode: "Processes per node",
         r_size: "Extent", r_cell: "Mesh", r_corner: "Corners (SW → NE)", r_total: "Points in total", r_dt: "Indicative time step (dtstep)", r_time: "Indicative run time",
         domname: "Domain name", bcmd: "Or from the command line on the server:", bd_dir: "Directory", bd_none: "not created yet", bd_running: "build running…", bd_ok: "done: executables and files are ready", bd_failed: "failed, see the log", bd_busy: "another build is running, try again later", bd_noapi: "the server does not accept the command: use the command line below", bd_name: "invalid name (letters, digits, _ . -)", bd_over: "This domain already exists: rewrite the files and rebuild if needed?", b_nodes: "nodes", b_cores: "cores", b_used: "MPI processes used", b_dec: "decomposition", b_sub: "points per process", r_exe: "Executable", w_changed: "The number of points has been adjusted: (N − 2) / processes must be an even integer in each direction.",
         w_oversub: "More processes than available cores (nodes × cores per node).", w_nodes: "These processes fit on fewer nodes.",
         w_small: "Subdomains of fewer than 16 points: little work per process, communication dominates.",
         w_origin: "Centre within 0.01° of (0°, 0°): MOLOCH reads a non-rotated grid.",
         est: "Indicative values, scaled from the Niamey reference run (342 × 338 × 60, 4 km, dtstep 45 s, 80 processes: 48 h in 1056 s).",
         next: "The grid and the decomposition are fixed at compile time: after changing dimensions.inc, moloch must be rebuilt; premoloch and the Slurm job use the same values.",
         hint: "Drag the domain to move it, a corner to resize it, the map to pan; wheel to zoom.",
         cursor: "Cursor", min: "min", h: "h", s: "s", km: "km", pts: "points"}
  };
  var L = "fr";
  function tr(k) { return (T[L] && T[L][k]) || T.en[k] || k; }
  function saved(k, d) { try { var v = window.localStorage.getItem(k); return v === null || v === undefined ? d : v; } catch (e) { return d; } }
  function save(k, v) { try { window.localStorage.setItem(k, v); } catch (e) {} }

  /* ------------------------------------------------------------------ stato */
  // dominio caricato all'avvio: slapis_4km (Niger e Burkina Faso, 4 km, 6 nodi x 28 core)
  var START = {rotated: false, clon: 4.9, clat: 16.1, dlat: 0.036, dlon: 0.0375, dlonauto: true, resmode: "dlat", nlon: 646, nlat: 458, nlev: 60, nlevg: 13,
               nodes: 6, cpn: 28, tasks: 168, px: 0, py: 0, mode: "nearest", hrun: 48, partition: "slapis"};
  var P = {}, D = null, WORLD = null;
  var view = {lon: 2, lat: 13, k: 20};          // centro della vista e pixel per grado di latitudine
  function copyState(src) { var k, o = {}; for (k in src) if (src.hasOwnProperty(k)) o[k] = src[k]; return o; }
  function num(id, def, lo, hi, integer) {
    var v = parseFloat(String($(id).value).replace(",", "."));
    if (isNaN(v)) v = def;
    if (integer) v = Math.round(v);
    if (lo !== null && v < lo) v = lo;
    if (hi !== null && v > hi) v = hi;
    return v;
  }
  function fmt(x, n) { return (Math.round(x * Math.pow(10, n)) / Math.pow(10, n)).toFixed(n); }

  /* ------------------------------------------------------------------ dai campi allo stato, e ritorno */
  function readInputs() {
    P.rotated = $("gridtype").value === "rot";
    P.clon = num("clon", P.clon, -180, 180); P.clat = num("clat", P.clat, -85, 85);
    // la risoluzione si da' con DLAT oppure in km; l'altro valore e DLON sono calcolati (DLON resta quello letto da un premoloch.inp finche' non si cambia la risoluzione)
    P.resmode = $("resmode").value === "km" ? "km" : "dlat";
    P.dlat = P.resmode === "km" ? MW.round(num("reskm", P.dlat * MW.KMDEG, 0.1, 200) / MW.KMDEG, 4) : num("dlat", P.dlat, 0.001, 2);
    if (P.dlat < 0.001) P.dlat = 0.001;
    if (P.dlonauto) P.dlon = MW.autoDlon(P.dlat, P.clat, P.rotated);
    P.nlon = num("nlon", P.nlon, 4, 20000, true); P.nlat = num("nlat", P.nlat, 4, 20000, true);
    P.nlev = num("nlev", P.nlev, 2, 400, true); P.nlevg = num("nlevg", P.nlevg, 1, 13, true);
    P.nodes = num("nodes", P.nodes, 1, 10000, true); P.cpn = num("cpn", P.cpn, 1, 1024, true);
    P.tasks = num("tasks", P.tasks, 1, 1000000, true);
    P.mode = $("mode").value; P.hrun = num("hrun", P.hrun, 1, 100000); P.partition = String($("partition").value || "slapis").replace(/[^A-Za-z0-9_.-]/g, "");
    var dv = String($("decomp").value || "auto").split("x");
    if (dv.length === 2 && (+dv[0]) * (+dv[1]) === P.tasks) { P.px = +dv[0]; P.py = +dv[1]; } else { P.px = 0; P.py = 0; }
  }
  function writeInputs() {
    $("gridtype").value = P.rotated ? "rot" : "reg";
    $("clon").value = MW.f4(P.clon); $("clat").value = MW.f4(P.clat);
    $("dlat").value = MW.f4(P.dlat); $("dlon").value = MW.f4(P.dlon); $("resmode").value = P.resmode;
    $("dlon").disabled = true; $("dlat").disabled = P.resmode === "km"; $("reskm").disabled = P.resmode !== "km";
    $("reskm").value = fmt(P.dlat * MW.KMDEG, 2);
    $("nlon").value = P.nlon; $("nlat").value = P.nlat; $("nlev").value = P.nlev; $("nlevg").value = P.nlevg;
    $("nodes").value = P.nodes; $("cpn").value = P.cpn; $("tasks").value = P.tasks; $("mode").value = P.mode; $("hrun").value = P.hrun; $("partition").value = P.partition;
    fillDecomp();
  }
  function fillDecomp() {
    var sel = $("decomp"), ps = MW.pairs(P.tasks), i, o, cur = P.px && P.py ? P.px + "x" + P.py : "auto";
    sel.innerHTML = "";
    o = document.createElement("option"); o.value = "auto"; o.textContent = tr("auto"); sel.appendChild(o);
    for (i = 0; i < ps.length; i++) { o = document.createElement("option"); o.value = ps[i][0] + "x" + ps[i][1]; o.textContent = ps[i][0] + " × " + ps[i][1]; sel.appendChild(o); }
    sel.value = cur;
  }

  /* ------------------------------------------------------------------ calcolo e risultati */
  function compute() {
    D = MW.domain(P);
    var rows = [], i, w = [], c1 = MW.tpoint(D, 0, 0), c2 = MW.tpoint(D, D.nlon - 1, D.nlat - 1);
    rows.push([tr("r_points"), D.nlon + " × " + D.nlat + " × " + D.nlev + (D.changed ? "  (" + tr("r_wanted") + " " + D.wantLon + " × " + D.wantLat + ")" : "")]);
    rows.push([tr("r_decomp"), D.px + " × " + D.py + " = " + D.tasks + (D.auto ? "  (" + tr("auto") + ")" : "")]);
    rows.push([tr("r_sub"), D.subLon + " × " + D.subLat]);
    rows.push([tr("r_pernode"), D.perNode.join(" / ")]);
    rows.push([tr("r_size"), fmt(D.wkm, 0) + " × " + fmt(D.hkm, 0) + " " + tr("km")]);
    rows.push([tr("r_cell"), fmt(D.dxkm, 2) + " × " + fmt(D.dykm, 2) + " " + tr("km")]);
    rows.push([tr("r_corner"), fmt(c1[1], 3) + "°, " + fmt(c1[0], 3) + "° → " + fmt(c2[1], 3) + "°, " + fmt(c2[0], 3) + "°"]);
    rows.push([tr("r_total"), String(D.points3).replace(/\B(?=(\d{3})+(?!\d))/g, " ")]);
    rows.push([tr("r_exe"), MW.exeName(D)]);
    rows.push([tr("r_dt"), D.dtstep + " " + tr("s")]);
    rows.push([tr("r_time"), duration(D.elapsed) + "  (" + fmt(D.hrun, 0) + " " + tr("h") + ")"]);
    var box = $("result"), dt, dd;
    box.innerHTML = "";
    for (i = 0; i < rows.length; i++) {
      dt = document.createElement("dt"); dt.textContent = rows[i][0]; dd = document.createElement("dd"); dd.textContent = rows[i][1];
      box.appendChild(dt); box.appendChild(dd);
    }
    $("cpubox").textContent = D.nodes + " " + tr("b_nodes") + " × " + D.cpn + " " + tr("b_cores") + " = " + D.nodes * D.cpn +
      (D.tasks !== D.nodes * D.cpn ? "  →  " + D.tasks + " " + tr("b_used") : "") + "\n" +
      tr("b_dec") + " " + D.px + " × " + D.py + (D.auto ? "  (" + tr("auto") + ")" : "") + "\n" +
      tr("b_sub") + ": (" + D.nlon + " − 2) / " + D.px + " = " + (D.nlon - 2) / D.px + ",  (" + D.nlat + " − 2) / " + D.py + " = " + (D.nlat - 2) / D.py;
    if (D.changed) w.push(tr("w_changed"));
    for (i = 0; i < D.warn.length; i++) w.push(tr("w_" + D.warn[i]));
    $("warn").textContent = w.join("\n"); $("warn").style.display = w.length ? "block" : "none";
    $("wkm").value = fmt(D.wkm, 0); $("hkm").value = fmt(D.hkm, 0);
    $("out_pre").textContent = MW.premolochText(D, P.nlevg);
    $("out_dim").textContent = MW.dimensionsText(D, P.nlevg);
    var dn = domName();
    var base = dirOf("domain");
    $("out_job").textContent = MW.slurmText(D, P.partition, base && dn ? base + "/" + dn + "/bin" : "");
    $("buildcmd").textContent = dirEnv() + (API ? API.script : "make_domain.sh") + " " + (dn || "NAME") + " " + buildArgs().join(" ");
    physDt();
    $("builddir").textContent = tr("bd_dir") + ": " + (base || "$MOLOCH_HOME/domain") + "/" + (dn || "…");
    draw();
  }
  function duration(sec) {
    if (sec < 90) return fmt(sec, 0) + " " + tr("s");
    if (sec < 5400) return fmt(sec / 60, 0) + " " + tr("min");
    return fmt(sec / 3600, 1) + " " + tr("h");
  }
  function refresh() { readInputs(); writeInputs(); compute(); }

  /* ------------------------------------------------------------------ carta */
  var cv = $("map"), ctx = cv.getContext("2d"), W = 800, H = 560;
  function kx() { return view.k * Math.cos(Math.max(-75, Math.min(75, view.lat)) * Math.PI / 180); }       // pixel per grado di longitudine
  function X(lon) { return W / 2 + (lon - view.lon) * kx(); }
  function Y(lat) { return H / 2 - (lat - view.lat) * view.k; }
  function lonOf(x) { return view.lon + (x - W / 2) / kx(); }
  function latOf(y) { return view.lat - (y - H / 2) / view.k; }
  function sizeCanvas() {
    var dpr = window.devicePixelRatio || 1;
    W = cv.clientWidth || 800; H = cv.clientHeight || 560;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  }
  function strokeLines(lines, color, width) {
    if (!lines) return;
    var w = lonOf(0), e = lonOf(W), s = latOf(H), n = latOf(0), i, j, ln, x0, x1, y0, y1, p;
    ctx.strokeStyle = color; ctx.lineWidth = width; ctx.beginPath();
    for (i = 0; i < lines.length; i++) {
      ln = lines[i]; x0 = 1e9; x1 = -1e9; y0 = 1e9; y1 = -1e9;
      for (j = 0; j < ln.length; j++) { p = ln[j]; if (p[0] < x0) x0 = p[0]; if (p[0] > x1) x1 = p[0]; if (p[1] < y0) y0 = p[1]; if (p[1] > y1) y1 = p[1]; }
      if (x1 < w || x0 > e || y1 < s || y0 > n) continue;
      ctx.moveTo(X(ln[0][0]), Y(ln[0][1]));
      for (j = 1; j < ln.length; j++) ctx.lineTo(X(ln[j][0]), Y(ln[j][1]));
    }
    ctx.stroke();
  }
  function niceStep(span) {
    var steps = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 30], i;
    for (i = 0; i < steps.length; i++) if (span / steps[i] <= 9) return steps[i];
    return 60;
  }
  function path(pts) {
    var i;
    ctx.beginPath(); ctx.moveTo(X(pts[0][0]), Y(pts[0][1]));
    for (i = 1; i < pts.length; i++) ctx.lineTo(X(pts[i][0]), Y(pts[i][1]));
  }
  function gridLine(i0, j0, i1, j1) {
    var k, n = 24, pts = [];
    for (k = 0; k <= n; k++) pts.push(MW.tpoint(D, i0 + (i1 - i0) * k / n, j0 + (j1 - j0) * k / n));
    path(pts); ctx.stroke();
  }
  function corners() {
    return [MW.tpoint(D, 0, 0), MW.tpoint(D, D.nlon - 1, 0), MW.tpoint(D, D.nlon - 1, D.nlat - 1), MW.tpoint(D, 0, D.nlat - 1)];
  }
  function draw() {
    if (!D) return;
    sizeCanvas();
    var i, w = lonOf(0), e = lonOf(W), s = latOf(H), n = latOf(0), st, v, c, used = [], x, y, k, ok, tw;
    ctx.fillStyle = "#eaf2f8"; ctx.fillRect(0, 0, W, H);
    if (WORLD) {
      ctx.fillStyle = "#cfe3f3"; ctx.strokeStyle = "#7fa8cc"; ctx.lineWidth = 0.7;
      for (i = 0; i < WORLD.lake.length; i++) { path(WORLD.lake[i]); ctx.closePath(); ctx.fill(); ctx.stroke(); }
      if (view.k > 12) strokeLines(WORLD.river, "#7fa8cc", 0.8);
      strokeLines(WORLD.border, "#8a8f98", 0.9);
      strokeLines(WORLD.coast, "#2b3440", 1.1);
    }
    // reticolo
    st = niceStep(Math.max(e - w, n - s));
    ctx.strokeStyle = "rgba(60,70,85,.22)"; ctx.lineWidth = 0.6; ctx.fillStyle = "#5d6877"; ctx.font = "11px system-ui, sans-serif"; ctx.textBaseline = "top"; ctx.textAlign = "left";
    for (v = Math.ceil(w / st) * st; v <= e; v += st) { ctx.beginPath(); ctx.moveTo(X(v), 0); ctx.lineTo(X(v), H); ctx.stroke(); ctx.fillText(fmt(v, st < 1 ? 1 : 0) + "°", X(v) + 3, 3); }
    for (v = Math.ceil(s / st) * st; v <= n; v += st) { ctx.beginPath(); ctx.moveTo(0, Y(v)); ctx.lineTo(W, Y(v)); ctx.stroke(); ctx.fillText(fmt(v, st < 1 ? 1 : 0) + "°", 3, Y(v) + 3); }
    // citta'
    if (WORLD && WORLD.city) {
      ctx.textBaseline = "middle";
      for (i = 0; i < WORLD.city.length && used.length < 60; i++) {
        c = WORLD.city[i];
        if (c[2] < w || c[2] > e || c[1] < s || c[1] > n) continue;
        if (!c[4] && c[3] < 4e7 / view.k) continue;                 // meno citta' quando la vista e' larga
        x = X(c[2]); y = Y(c[1]); tw = ctx.measureText(c[0]).width; ok = true;
        for (k = 0; k < used.length; k++) if (x + tw + 8 > used[k][0] && x - 4 < used[k][1] && Math.abs(y - used[k][2]) < 13) { ok = false; break; }
        if (!ok) continue;
        used.push([x - 4, x + tw + 8, y]);
        ctx.fillStyle = "#1c2430"; ctx.beginPath(); ctx.arc(x, y, c[4] ? 2.8 : 2, 0, 6.2832); ctx.fill();
        ctx.fillStyle = "#2b3440"; ctx.fillText(c[0], x + 6, y);
      }
    }
    // dominio: area, sottodomini, contorno, maniglie
    var o = MW.outline(D, 24);
    path(o); ctx.closePath(); ctx.fillStyle = "rgba(31,95,168,.13)"; ctx.fill();
    ctx.strokeStyle = "rgba(31,95,168,.55)"; ctx.lineWidth = 0.8;
    if (D.px <= 64 && D.py <= 64) {
      for (i = 1; i < D.px; i++) { v = i * (D.nlon - 2) / D.px + 0.5; gridLine(v, 0, v, D.nlat - 1); }
      for (i = 1; i < D.py; i++) { v = i * (D.nlat - 2) / D.py + 0.5; gridLine(0, v, D.nlon - 1, v); }
    }
    path(o); ctx.closePath(); ctx.strokeStyle = "#1f5fa8"; ctx.lineWidth = 2.2; ctx.stroke();
    c = corners();
    for (i = 0; i < 4; i++) { ctx.fillStyle = "#ffffff"; ctx.strokeStyle = "#1f5fa8"; ctx.lineWidth = 2; ctx.beginPath(); ctx.rect(X(c[i][0]) - 5, Y(c[i][1]) - 5, 10, 10); ctx.fill(); ctx.stroke(); }
    c = MW.tpoint(D, (D.nlon - 1) / 2, (D.nlat - 1) / 2);
    ctx.strokeStyle = "#1f5fa8"; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(X(c[0]) - 7, Y(c[1])); ctx.lineTo(X(c[0]) + 7, Y(c[1])); ctx.moveTo(X(c[0]), Y(c[1]) - 7); ctx.lineTo(X(c[0]), Y(c[1]) + 7); ctx.stroke();
    ctx.fillStyle = "#1f5fa8"; ctx.font = "600 12px system-ui, sans-serif"; ctx.textBaseline = "bottom"; ctx.textAlign = "left";
    c = MW.tpoint(D, 0, D.nlat - 1);
    ctx.fillText(D.nlon + " × " + D.nlat + "  ·  " + D.px + " × " + D.py, X(c[0]) + 4, Y(c[1]) - 5);
  }
  function fit() {
    var b = MW.bbox(D), m = 0.25;
    view.lon = (b.w + b.e) / 2; view.lat = (b.s + b.n) / 2;
    sizeCanvas();
    var kLat = H / ((b.n - b.s) * (1 + 2 * m)), kLon = W / ((b.e - b.w) * (1 + 2 * m)) / Math.cos(Math.max(-75, Math.min(75, view.lat)) * Math.PI / 180);
    view.k = Math.max(1.5, Math.min(2000, Math.min(kLat, kLon)));
    draw();
  }
  function world() { view.lon = 10; view.lat = 15; sizeCanvas(); view.k = Math.max(1.5, H / 170); draw(); }

  /* ------------------------------------------------------------------ mouse sulla carta */
  var drag = null;
  function pos(ev) { var r = cv.getBoundingClientRect(); return {x: ev.clientX - r.left, y: ev.clientY - r.top}; }
  function inside(lon, lat) {
    var r = P.rotated ? MW.antirot(D.x0, D.y0, lon, lat) : [lon, lat];
    var i = (r[0] - D.alon0) / D.dlon, j = (r[1] - D.alat0 - D.dlat / 2) / D.dlat;
    return i >= 0 && i <= D.nlon - 1 && j >= 0 && j <= D.nlat - 1;
  }
  function hitCorner(p) {
    var c = corners(), i;
    for (i = 0; i < 4; i++) if (Math.abs(X(c[i][0]) - p.x) < 9 && Math.abs(Y(c[i][1]) - p.y) < 9) return i;
    return -1;
  }
  function onDown(ev) {
    if (!D) return;
    var p = pos(ev), lon = lonOf(p.x), lat = latOf(p.y);
    if (hitCorner(p) >= 0) drag = {type: "size"};
    else if (inside(lon, lat)) drag = {type: "move", dlon: lon - P.clon, dlat: lat - P.clat};
    else drag = {type: "pan", x: p.x, y: p.y};
    if (ev.preventDefault) ev.preventDefault();
  }
  function onMove(ev) {
    var p = pos(ev), lon = lonOf(p.x), lat = latOf(p.y), r;
    $("cursor").textContent = fmt(lat, 3) + "°, " + fmt(lon, 3) + "°";
    if (!drag) { cv.style.cursor = !D ? "default" : hitCorner(p) >= 0 ? "nwse-resize" : inside(lon, lat) ? "move" : "grab"; return; }
    if (drag.type === "pan") {
      view.lon -= (p.x - drag.x) / kx(); view.lat += (p.y - drag.y) / view.k;
      if (view.lat > 85) view.lat = 85; if (view.lat < -85) view.lat = -85;
      drag.x = p.x; drag.y = p.y; draw(); return;
    }
    if (drag.type === "move") {
      P.clon = MW.round(Math.max(-180, Math.min(180, lon - drag.dlon)), 3); P.clat = MW.round(Math.max(-85, Math.min(85, lat - drag.dlat)), 3);
      if (P.dlonauto) P.dlon = MW.autoDlon(P.dlat, P.clat, P.rotated);
    } else {                                                        // ridimensiona attorno al centro
      r = P.rotated ? MW.antirot(P.clon, P.clat, lon, lat) : [lon - P.clon, lat - P.clat];
      P.nlon = Math.max(4, Math.round(2 * Math.abs(r[0]) / P.dlon) + 1); P.nlat = Math.max(4, Math.round(2 * Math.abs(r[1]) / P.dlat) + 1);
    }
    writeInputs(); compute();
  }
  function onUp() { drag = null; }
  function onWheel(ev) {
    var p = pos(ev), lon = lonOf(p.x), lat = latOf(p.y), f = ev.deltaY < 0 ? 1.25 : 0.8;
    view.k = Math.max(1.5, Math.min(2000, view.k * f));
    view.lat = lat + (p.y - H / 2) / view.k; view.lon = lon - (p.x - W / 2) / kx();
    if (ev.preventDefault) ev.preventDefault();
    draw();
  }

  /* ------------------------------------------------------------------ comandi */
  function applyTexts() {
    var els = document.querySelectorAll("[data-t]"), i;
    document.documentElement.lang = L; $("lang").value = L;
    for (i = 0; i < els.length; i++) els[i].textContent = tr(els[i].getAttribute("data-t"));
  }
  function on(id, evn, f) { $(id).addEventListener(evn, f); }
  /* ------------------------------------------------------------------ compilazione sul server */
  var API = null, pollName = "", pollBase = "", ROLES = ["src", "domain", "geo", "gfs", "runs", "viewer"];
  // le cartelle vengono dalla configurazione (tab "Dirs & Tools"): qui serve solo quella dei domini
  function dirOf(r) { return r === "domain" && API ? API.base : ""; }
  function dirEnv() { return ""; }
  function domName() { var v = String($("domname").value || ""); return /^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$/.test(v) ? v : ""; }
  // gli stessi valori della pagina: punti gia' aggiustati e decomposizione esplicita
  function buildParams() {
    return {rotated: D.rotated ? 1 : 0, clon: MW.f4(P.clon), clat: MW.f4(P.clat), dlat: MW.f4(P.dlat), dlon: MW.f4(P.dlon), nlon: D.nlon, nlat: D.nlat, nlev: D.nlev, nlevg: P.nlevg,
            nodes: P.nodes, cpn: P.cpn, tasks: P.tasks, px: D.px, py: D.py, hrun: P.hrun, mode: "nearest", partition: P.partition};
  }
  function buildArgs() { var p = buildParams(), k, a = []; for (k in p) if (p.hasOwnProperty(k)) a.push(k + "=" + p[k]); return a; }
  var ajax = M360.ajax;         // con la chiave del wizard in ogni richiesta
  /* opzioni fisiche: i valori del gruppo &model che non riguardano la singola corsa */
  var PHYS = [], physFromDomain = false, dtTouched = false;
  function fillPhys(list, fromDomain) {
    var box = $("phys"), i, j, m, lab, inp, sp, item, desc, parts;
    PHYS = list || []; physFromDomain = !!fromDomain; dtTouched = !!fromDomain;
    box.innerHTML = "";
    for (i = 0; i < PHYS.length; i++) {
      m = PHYS[i]; lab = document.createElement("label"); sp = document.createElement("span"); sp.textContent = m.key;
      inp = document.createElement("input"); inp.id = "ph_" + m.key;
      if (m.type === "bool") { lab.className = "chk2"; inp.type = "checkbox"; inp.checked = String(m.value).toLowerCase() === ".true."; lab.appendChild(inp); lab.appendChild(sp); }
      else { lab.className = "f"; inp.type = "text"; inp.value = m.value; lab.appendChild(sp); lab.appendChild(inp); }
      // sotto il campo la descrizione presa dai commenti di moloch360.inp; i valori ammessi uno per riga
      item = document.createElement("div"); item.className = "phitem"; item.appendChild(lab);
      parts = String(m.doc || "").split(" | ");
      for (j = 0; j < parts.length; j++) {
        desc = document.createElement("div"); desc.className = j ? "phdesc opt" : "phdesc"; desc.textContent = parts[j] || tr("nodesc"); item.appendChild(desc);
      }
      box.appendChild(item);
    }
    if ($("ph_dtstep")) $("ph_dtstep").addEventListener("change", function () { dtTouched = true; });
    if (D) physDt();
  }
  function physDt() { if (!dtTouched && PHYS.length && $("ph_dtstep") && D) $("ph_dtstep").value = D.dtstep + "."; }   // passo di tempo indicativo per la griglia
  function physValues() {
    var o = {}, i, m, e;
    for (i = 0; i < PHYS.length; i++) { m = PHYS[i]; e = $("ph_" + m.key); o[m.key] = m.type === "bool" ? (e.checked ? ".true." : ".false.") : String(e.value).replace(/\s+/g, ""); }
    return o;
  }
  function savePhys() {
    var n = domName();
    ajax("POST", "api/model", JSON.stringify({name: n, values: physValues()}), function (code) {
      $("phys_msg").textContent = code === 200 ? tr("phys_saved") : code === 403 ? tr("bd_key") : tr("phys_fail");
    });
  }
  function fillDomains(sel) {
    ajax("GET", "api/domains", null, function (code, o) {
      var boxes = ["domlist", "buildsel"], b, box, i, op, list = code === 200 && o ? o.domains : [], keep;
      for (b = 0; b < boxes.length; b++) {
        box = $(boxes[b]); keep = sel || box.value;
        box.innerHTML = "";
        if (!list.length) { op = document.createElement("option"); op.value = ""; op.textContent = tr("no_domains"); box.appendChild(op); }
        for (i = 0; i < list.length; i++) {
          op = document.createElement("option"); op.value = list[i].name;
          op.textContent = list[i].name + (list[i].grid ? "  (" + list[i].grid + ")" : "") + (b === 1 ? "  –  " + tr(list[i].ready ? "done" : "todo") : "");
          box.appendChild(op);
        }
        for (i = 0; i < list.length; i++) if (list[i].name === keep) box.value = keep;
      }
      $("domload").disabled = !list.length; $("build").disabled = !list.length || !!pollName;
    });
  }
  function loadDomain() {
    var n = String($("domlist").value || ""), msg = $("impmsg");
    if (!n) return;
    ajax("GET", "api/domain?name=" + encodeURIComponent(n), null, function (code, d) {
      var a, k, ints = ["nlon", "nlat", "nlev", "nlevg", "nodes", "cpn", "tasks", "px", "py"], reals = ["clon", "clat", "dlat", "dlon", "hrun"], i;
      if (code !== 200 || !d) { msg.textContent = tr("dom_fail"); msg.style.display = "block"; return; }
      msg.style.display = "none"; a = d.args || {};
      P = copyState(START);
      if (a.rotated !== undefined) P.rotated = String(a.rotated) === "1";
      for (i = 0; i < ints.length; i++) { k = ints[i]; if (a[k] !== undefined && a[k] !== "") P[k] = parseInt(a[k], 10); }
      for (i = 0; i < reals.length; i++) { k = reals[i]; if (a[k] !== undefined && a[k] !== "") P[k] = parseFloat(a[k]); }
      if (a.partition) P.partition = a.partition;
      P.dlonauto = !a.dlon || Math.abs(MW.autoDlon(P.dlat, P.clat, P.rotated) - P.dlon) < 1e-9;
      $("domname").value = n; save("mw_domname", n);
      writeInputs(); compute(); fit();
      if (d.model && d.model.length) fillPhys(d.model, true);
    });
  }
  /* creazione del dominio (solo i file) e compilazione del modello: due passi distinti */
  var pollWhat = "";            // "create" oppure "build": dove scrivere l'avanzamento
  function outMsg(id, key, log) { $(id).textContent = tr(key) + (log ? "\n\n" + log : ""); $(id).style.display = "block"; }
  function buildMsg(key, log) { outMsg(pollWhat === "create" ? "createout" : "buildout", key, log); }
  function busyButtons(on) { $("create").disabled = on; $("build").disabled = on; }
  function poll() {
    var n = pollName;
    if (!n) return;
    ajax("GET", "api/status?name=" + encodeURIComponent(n), null, function (code, o) {
      if (n !== pollName) return;
      if (code !== 200 || !o) { buildMsg("bd_noapi"); pollName = ""; busyButtons(false); return; }
      if (o.status === "running") { buildMsg(pollWhat === "create" ? "cr_running" : "bd_running", o.log); window.setTimeout(poll, 3000); return; }
      buildMsg(o.status === "failed" ? "bd_failed" : o.status !== "ok" ? "bd_none" : pollWhat === "create" ? "cr_ok" : "bd_ok", o.log);
      pollName = ""; busyButtons(false); fillDomains(n);
    });
  }
  function fail(code, o) {
    buildMsg(code === 409 ? (o && o.error === "noconf" ? "bd_noconf" : "bd_busy") : code === 404 ? "bd_nodomain" : code === 400 ? "bd_name" : code === 403 ? "bd_key" : "bd_noapi");
  }
  function createDomain(overwrite) {
    var n = domName();
    pollWhat = "create";
    if (!n) { buildMsg("bd_name"); return; }
    busyButtons(true);
    var req = {name: n, overwrite: !!overwrite, compile: false, params: buildParams(), model: physValues()};
    ajax("POST", "api/build", JSON.stringify(req), function (code, o) {
      if (code === 200) { pollName = n; buildMsg("cr_running"); window.setTimeout(poll, 1000); return; }
      busyButtons(false);
      if (code === 409 && o && o.error === "exists") { if (window.confirm(tr("bd_over"))) createDomain(true); return; }
      fail(code, o);
    });
  }
  function startBuild() {
    var n = String($("buildsel").value || "");
    pollWhat = "build";
    if (!n) { buildMsg("bd_nodomain"); return; }
    busyButtons(true);
    ajax("POST", "api/compile", JSON.stringify({name: n, force: !!$("force").checked}), function (code, o) {
      if (code === 200) { pollName = n; buildMsg("bd_running"); window.setTimeout(poll, 1500); return; }
      busyButtons(false); fail(code, o);
    });
  }
  function saveText(id, name) {
    var a = document.createElement("a"), url;
    try { url = window.URL.createObjectURL(new window.Blob([$(id).textContent], {type: "text/plain"})); }
    catch (e) { url = "data:text/plain;charset=utf-8," + encodeURIComponent($(id).textContent); }
    a.href = url; a.download = name; a.style.display = "none";
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
  }
  function copyText(id, btn) {
    var text = $(id).textContent, ta;
    function done() { btn.textContent = tr("copied"); window.setTimeout(function () { btn.textContent = tr("copy"); }, 1500); }
    if (window.navigator && window.navigator.clipboard && window.navigator.clipboard.writeText) { window.navigator.clipboard.writeText(text).then(done, function () {}); return; }
    ta = document.createElement("textarea"); ta.value = text; document.body.appendChild(ta); ta.select();
    try { document.execCommand("copy"); done(); } catch (e) {}
    document.body.removeChild(ta);
  }
  function init() {
    var k, ids, i;
    P = copyState(START);                  // si parte sempre dal dominio di prova sahel_4km
    k = String(saved("lang", (window.navigator && window.navigator.language) || "fr")).slice(0, 2); if (T[k]) L = k;
    applyTexts(); writeInputs(); compute(); fit();

    ids = ["gridtype", "clon", "clat", "nlon", "nlat", "nlev", "nlevg", "nodes", "cpn", "mode", "hrun", "partition", "decomp"];
    for (i = 0; i < ids.length; i++) on(ids[i], "change", refresh);
    on("tasks", "change", function () { $("decomp").value = "auto"; refresh(); });
    ids = ["resmode", "dlat", "reskm"];    // cambiando la risoluzione DLON torna a essere calcolato
    for (i = 0; i < ids.length; i++) on(ids[i], "change", function () { P.dlonauto = true; refresh(); });
    on("wkm", "change", function () { readInputs(); $("nlon").value = Math.max(4, Math.round(num("wkm", D.wkm, 1, 1e6) / D.dxkm) + 1); refresh(); });
    on("hkm", "change", function () { readInputs(); $("nlat").value = Math.max(4, Math.round(num("hkm", D.hkm, 1, 1e6) / D.dykm) + 1); refresh(); });
    on("allcores", "click", function () { readInputs(); $("tasks").value = P.nodes * P.cpn; $("decomp").value = "auto"; refresh(); });
    on("fit", "click", fit); on("world", "click", world); on("domload", "click", loadDomain); on("phys_save", "click", savePhys);
    on("lang", "change", function () { L = $("lang").value; save("lang", L); applyTexts(); writeInputs(); compute(); });
    $("domname").value = saved("mw_domname", "sahel_4km");
    on("domname", "change", function () { save("mw_domname", $("domname").value); compute(); });
    on("build", "click", startBuild); on("create", "click", function () { createDomain(false); });
    window.M360REFRESH = function () { fillDomains(""); };       // chiamata dalla pagina a tab quando si torna su questo tab
    on("copy_cmd", "click", function () { copyText("buildcmd", $("copy_cmd")); });
    ajax("GET", "api/info", null, function (code, o) { if (code === 200 && o && o.base) { API = o; compute(); } });
    ajax("GET", "api/model", null, function (code, o) { if (code === 200 && o && o.model && !physFromDomain) fillPhys(o.model, false); });
    fillDomains("");
    // dentro la pagina a tab: titolo e lingua sono quelli della pagina che la contiene
    try { if (window.parent && window.parent !== window && document.querySelector) document.querySelector("header").style.display = "none"; } catch (e) {}
    on("save_pre", "click", function () { saveText("out_pre", "premoloch.inp"); });
    on("save_dim", "click", function () { saveText("out_dim", "dimensions.inc"); });
    on("save_job", "click", function () { saveText("out_job", "moloch_job.sh"); });
    on("copy_pre", "click", function () { copyText("out_pre", $("copy_pre")); });
    on("copy_dim", "click", function () { copyText("out_dim", $("copy_dim")); });
    on("copy_job", "click", function () { copyText("out_job", $("copy_job")); });
    cv.addEventListener("mousedown", onDown); window.addEventListener("mousemove", onMove); window.addEventListener("mouseup", onUp);
    cv.addEventListener("wheel", onWheel); cv.addEventListener("dblclick", fit);
    window.addEventListener("resize", draw);

    var rq = new XMLHttpRequest();
    rq.open("GET", "world.json");
    rq.onload = function () { try { WORLD = JSON.parse(rq.responseText); draw(); } catch (e) {} };
    rq.send();
  }
  window.MWAPP = {init: init, state: function () { return {P: P, D: D, view: view}; }};
  init();
})();
