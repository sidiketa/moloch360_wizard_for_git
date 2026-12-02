/* MOLOCH domain wizard - calcoli (senza interfaccia). Scritto in JavaScript ES5.
   Le formule della griglia sono quelle dei sorgenti MOLOCH (CNR-ISAC):
   - common_routines.F90, rot_grid: da coordinate ruotate a geografiche; la griglia e' ruotata se |X0| > 0.01 o |Y0| > 0.01;
   - premoloch.F90: punti T in  ALON0 + (i-1) DLON,  ALAT0 + DLAT/2 + (j-1) DLAT;  (ALON0, ALAT0) e' l'angolo SW (punto V);
   - moloch_module.F90: nlon = (gnlon-2)/nprocsx + 2, quindi (gnlon-2) deve essere multiplo di nprocsx (lo stesso in latitudine). */
var MW = (function () {
  "use strict";
  var RAD = Math.PI / 180, KMDEG = 111.195;      // km per grado di latitudine (raggio terrestre 6371 km)

  function isRotated(x0, y0) { return Math.abs(x0) > 0.01 || Math.abs(y0) > 0.01; }

  // coordinate ruotate (xr, yr) -> geografiche [lon, lat]; centro di rotazione (x0, y0); come rot_grid
  function rot(x0, y0, xr, yr) {
    if (!isRotated(x0, y0)) return [xr, yr];
    var zx0 = x0 * RAD, zy0 = y0 * RAD, zlon = xr * RAD, zlat = yr * RAD;
    var s = Math.cos(zy0) * Math.sin(zlat) + Math.sin(zy0) * Math.cos(zlat) * Math.cos(zlon);
    if (s > 1) s = 1; if (s < -1) s = -1;
    var lat = Math.asin(s);
    var arg = (-Math.sin(zlat) * Math.sin(zy0) + Math.cos(zy0) * Math.cos(zlat) * Math.cos(zlon)) / Math.cos(lat);
    if (arg > 1) arg = 1; if (arg < -1) arg = -1;
    var lon = Math.abs(Math.abs(lat / RAD) - 90) > 1e-7 ? (zlon < 0 ? zx0 - Math.acos(arg) : zx0 + Math.acos(arg)) / RAD : 0;
    if (lon > 180) lon -= 360; if (lon < -180) lon += 360;
    return [lon, lat / RAD];
  }
  // geografiche (lon, lat) -> ruotate [xr, yr]; inversa di rot
  function antirot(x0, y0, lon, lat) {
    if (!isRotated(x0, y0)) return [lon, lat];
    var zy0 = y0 * RAD, dl = (lon - x0) * RAD, zlat = lat * RAD;
    var s = Math.cos(zy0) * Math.sin(zlat) - Math.sin(zy0) * Math.cos(zlat) * Math.cos(dl);
    if (s > 1) s = 1; if (s < -1) s = -1;
    var xr = Math.atan2(Math.cos(zlat) * Math.sin(dl), Math.sin(zy0) * Math.sin(zlat) + Math.cos(zy0) * Math.cos(zlat) * Math.cos(dl));
    return [xr / RAD, Math.asin(s) / RAD];
  }
  function round(x, n) { var k = Math.pow(10, n); return Math.round(x * k) / k; }

  // coppie (nprocsx, nprocsy) con prodotto n
  function pairs(n) {
    var out = [], a;
    for (a = 1; a <= n; a++) if (n % a === 0) out.push([a, n / a]);
    return out;
  }
  // numero di punti che rispetta la regola MOLOCH, a partire da quello voluto: N = k * 2p + 2,
  // cioe' (N - 2) / p intero e pari
  function adjust(n, p, mode) {
    p = 2 * p;
    var k = (n - 2) / p;
    k = mode === "up" ? Math.ceil(k - 1e-9) : mode === "down" ? Math.floor(k + 1e-9) : Math.round(k);
    if (k < 1) k = 1;
    return k * p + 2;
  }
  // la coppia che da' sottodomini piu' vicini a un quadrato (in numero di punti)
  function bestPair(tasks, nlon, nlat) {
    var ps = pairs(tasks), best = ps[0], bd = Infinity, i, d;
    for (i = 0; i < ps.length; i++) {
      d = Math.abs(Math.log((nlon - 2) / ps[i][0]) - Math.log((nlat - 2) / ps[i][1]));
      if (d < bd - 1e-12) { bd = d; best = ps[i]; }
    }
    return best;
  }
  // DLON per una griglia non ruotata (celle quadrate alla latitudine del centro) o ruotata (uguale a DLAT)
  function autoDlon(dlat, clat, rotated) { return rotated ? dlat : round(dlat / Math.cos(clat * RAD), 4); }

  /* Dominio completo a partire dalle scelte dell'utente.
     in: {rotated, clon, clat, dlat, dlon, nlon, nlat, nlev, nodes, cpn, tasks, px, py (0 = automatico), mode, hrun}
     i numeri di punti chiesti (nlon, nlat) vengono aggiustati con la regola MOLOCH. */
  function domain(p) {
    var d = {rotated: !!p.rotated, clon: p.clon, clat: p.clat, dlat: p.dlat, dlon: p.dlon, nlev: p.nlev,
             nodes: p.nodes, cpn: p.cpn, tasks: p.tasks, wantLon: p.nlon, wantLat: p.nlat, warn: []};
    var pr = p.px && p.py && p.px * p.py === p.tasks ? [p.px, p.py] : bestPair(p.tasks, p.nlon, p.nlat);
    d.px = pr[0]; d.py = pr[1]; d.auto = !(p.px && p.py && p.px * p.py === p.tasks);
    d.nlon = adjust(p.nlon, d.px, p.mode); d.nlat = adjust(p.nlat, d.py, p.mode);
    d.subLon = (d.nlon - 2) / d.px + 2; d.subLat = (d.nlat - 2) / d.py + 2;        // nlon, nlat di moloch_module.F90
    // un centro di rotazione entro 0.01 gradi da (0, 0) verrebbe letto come griglia non ruotata
    d.x0 = d.rotated ? p.clon : 0; d.y0 = d.rotated ? p.clat : 0;
    if (d.rotated && !isRotated(d.x0, d.y0)) { d.rotated = false; d.x0 = 0; d.y0 = 0; d.warn.push("origin"); }
    d.alon0 = round((d.rotated ? 0 : p.clon) - (d.nlon - 1) / 2 * p.dlon, 4);
    d.alat0 = round((d.rotated ? 0 : p.clat) - d.nlat / 2 * p.dlat, 4);
    d.dxkm = p.dlon * KMDEG * (d.rotated ? 1 : Math.cos(p.clat * RAD)); d.dykm = p.dlat * KMDEG;
    d.wkm = (d.nlon - 1) * d.dxkm; d.hkm = (d.nlat - 1) * d.dykm;
    d.points = d.nlon * d.nlat; d.points3 = d.points * p.nlev;
    d.perNode = []; var left = p.tasks, i, n;
    for (i = 0; i < p.nodes; i++) { n = Math.ceil(left / (p.nodes - i)); d.perNode.push(n); left -= n; }
    if (p.tasks > p.nodes * p.cpn) d.warn.push("oversub");
    if (p.nodes > 1 && p.tasks <= (p.nodes - 1) * p.cpn) d.warn.push("nodes");
    if (d.subLon - 2 < 16 || d.subLat - 2 < 16) d.warn.push("small");
    if (Math.abs(d.nlon - p.nlon) > 0 || Math.abs(d.nlat - p.nlat) > 0) d.changed = true;
    // passo di tempo e durata: scalati dalla corsa di riferimento (Niamey 342x338x60, 4 km, dtstep 45 s,
    // 80 processi: 48 h di previsione in 1056 s). Solo indicativi.
    var dmin = Math.min(d.dxkm, d.dykm);
    d.dtstep = Math.max(1, Math.floor(45 * dmin / 4.0));
    var steps = (p.hrun || 24) * 3600 / d.dtstep;
    d.hrun = p.hrun || 24;
    d.elapsed = 1056 * 80 / (342 * 338 * 60 * 3840) * d.points3 * steps / p.tasks;
    return d;
  }
  // punti T del dominio: coordinate geografiche del punto (i, j), con i = 0..nlon-1, j = 0..nlat-1 (anche frazionari)
  function tpoint(d, i, j) { return rot(d.x0, d.y0, d.alon0 + i * d.dlon, d.alat0 + d.dlat / 2 + j * d.dlat); }
  // contorno del dominio (punti T esterni), n punti per lato
  function outline(d, n) {
    var out = [], k, a = d.nlon - 1, b = d.nlat - 1;
    for (k = 0; k < n; k++) out.push(tpoint(d, a * k / n, 0));
    for (k = 0; k < n; k++) out.push(tpoint(d, a, b * k / n));
    for (k = 0; k < n; k++) out.push(tpoint(d, a - a * k / n, b));
    for (k = 0; k < n; k++) out.push(tpoint(d, 0, b - b * k / n));
    return out;
  }
  function bbox(d) {
    var o = outline(d, 40), w = 1e9, e = -1e9, s = 1e9, n = -1e9, i;
    for (i = 0; i < o.length; i++) { if (o[i][0] < w) w = o[i][0]; if (o[i][0] > e) e = o[i][0]; if (o[i][1] < s) s = o[i][1]; if (o[i][1] > n) n = o[i][1]; }
    return {w: w, e: e, s: s, n: n};
  }
  function f4(x) { var s = round(x, 4).toFixed(4).replace(/0+$/, ""); return /\.$/.test(s) ? s + "0" : s; }
  function exeName(d) { return "moloch_" + d.nlon + "x" + d.nlat + "x" + d.nlev + "_p" + d.px + "x" + d.py; }
  // file di configurazione completi, con la stessa sintassi di quelli installati (share/moloch/test_niamey)
  // profondita' (m) dei livelli di suolo della configurazione di riferimento; premoloch conta i valori prima
  // del primo -9999. e quel numero deve essere uguale a nlevg di dimensions.inc
  var SOIL = ["0.05", "0.13", "0.32", "0.69", "1.30", "2.21", "3.48", "5.17", "7.34", "10.05", "13.36", "17.33", "22.02"];
  function premolochText(d, nlevg) {
    var n = Math.max(1, Math.min(SOIL.length, nlevg || SOIL.length)), a = SOIL.slice(0, n), b = [], i;
    for (i = n; i < 20; i++) b.push("-9999.");
    return "&PARAM_PREMOLOCH\n INPUT_FORMAT=\"GRIB2\", INPUT_FILE_STD=2,\n" +
           " NLON=" + d.nlon + ", NLAT=" + d.nlat + ", NLEV=" + d.nlev + ",\n DLON=" + f4(d.dlon) + ", DLAT=" + f4(d.dlat) + ",\n X0=" + f4(d.x0) + ", Y0=" + f4(d.y0) +
           ",\n ALON0=" + f4(d.alon0) + ", ALAT0=" + f4(d.alat0) + ", A0=0.5, B0=0.5,\n" +
           " SOIL_LEV0=" + a.join(", ") + ",\n " + b.join(", ") + ",\n" +
           " INST_START=1, INST_STOP=1,\n NLEV_ATM_INP_MAX=200, NLEV_SOIL_INP_MAX=20\n&END\n\n" +
           "! MOLOCH domain wizard: " + d.nlon + " x " + d.nlat + " x " + d.nlev + ", " + (d.rotated ? "rotated grid" : "non rotated grid") + ", " + n + " soil levels\n" +
           "! NLON, NLAT, NLEV and the number of SOIL_LEV0 values before -9999. must be equal to\n" +
           "! gnlon, gnlat, nlev and nlevg of dimensions.inc\n";
  }
  function dimensionsText(d, nlevg) {
    return "integer, parameter :: gnlon=" + d.nlon + ", gnlat=" + d.nlat + ", nlev=" + d.nlev + ", nlevg=" + nlevg + "\ninteger, parameter :: nprocsx=" + d.px + ", nprocsy=" + d.py + "\n";
  }
  function hms(s) { function z(x) { return (x < 10 ? "0" : "") + x; } return z(Math.floor(s / 3600)) + ":" + z(Math.floor(s % 3600 / 60)) + ":00"; }
  function slurmText(d, partition, bindir) {
    // con bindir (cartella bin di un dominio) il job usa gli script della cartella scripts/ accanto
    var lim = Math.max(1800, Math.ceil(2 * d.elapsed / 600) * 600), exe = exeName(d), dom = bindir ? bindir.replace(/\/bin\/?$/, "") : "";
    return "#!/bin/bash\n#SBATCH --job-name=moloch\n#SBATCH --partition=" + partition + "\n#SBATCH --nodes=" + d.nodes + "\n#SBATCH --ntasks=" + d.tasks +
           "\n#SBATCH --exclusive\n#SBATCH --time=" + hms(lim) + "\n#SBATCH --output=slurm_moloch_%j.out\n" +
           "# Moloch run (" + d.nlon + "x" + d.nlat + "x" + d.nlev + "): " + d.tasks + " MPI tasks (" + d.px + "x" + d.py + ") on " + d.nodes + " node" + (d.nodes > 1 ? "s" : "") + " of the " + partition + " partition.\n" +
           "# Submit from the run directory, which must contain premodel/ and config/moloch.inp:\n#   cd <run directory>; sbatch " + (dom ? dom + "/scripts" : "config") + "/moloch_job.sh\n" +
           "# MOLOCH_EXE (optional): model executable to use instead of the installed one.\n" +
           "source $MOLOCH_HOME/etc/moloch_env.sh\nRUN=$SLURM_SUBMIT_DIR\nEXE=${MOLOCH_EXE:-" + (bindir || "$MOLOCH_HOME/bin") + "/" + exe + "}\n" +
           "echo \"nodes: $SLURM_JOB_NODELIST  tasks: $SLURM_NTASKS  executable: $EXE\"\nSTART=$(date +%s)\n" +
           "bash " + (dom ? dom : "$MOLOCH_HOME/share/moloch") + "/scripts/run_moloch.sh $EXE $SLURM_NTASKS $RUN/premodel $RUN/config/moloch.inp $RUN/model --map-by core --bind-to core; RC=$?\n" +
           "echo \"elapsed: $(( $(date +%s) - START )) s\"\nexit $RC\n";
  }
  // legge NLON, NLAT, DLON... da un testo di premoloch.inp; restituisce le scelte equivalenti (centro, passo, punti)
  function parseNamelist(text) {
    var v = {}, keys = ["NLON", "NLAT", "NLEV", "DLON", "DLAT", "X0", "Y0", "ALON0", "ALAT0"], i, m;
    text = text.replace(/!.*$/gm, "");
    for (i = 0; i < keys.length; i++) {
      m = new RegExp("(^|[\\s,])" + keys[i] + "\\s*=\\s*([-+0-9.eEdD]+)", "i").exec(text);
      if (m) v[keys[i]] = parseFloat(m[2].replace(/[dD]/, "e"));
    }
    for (i = 0; i < keys.length; i++) if (i !== 2 && !(keys[i] in v)) return null;
    var rotated = isRotated(v.X0, v.Y0);
    return {rotated: rotated, nlon: v.NLON, nlat: v.NLAT, nlev: v.NLEV || 60, dlon: v.DLON, dlat: v.DLAT,
            clon: round((rotated ? v.X0 : 0) + v.ALON0 + (v.NLON - 1) / 2 * v.DLON - (rotated ? 0 : 0), 4),
            clat: round((rotated ? v.Y0 : 0) + v.ALAT0 + v.NLAT / 2 * v.DLAT, 4),
            shifted: rotated && (Math.abs(v.ALON0 + (v.NLON - 1) / 2 * v.DLON) > 1e-3 || Math.abs(v.ALAT0 + v.NLAT / 2 * v.DLAT) > 1e-3)};
  }
  return {KMDEG: KMDEG, isRotated: isRotated, rot: rot, antirot: antirot, round: round, pairs: pairs, adjust: adjust, bestPair: bestPair,
          autoDlon: autoDlon, domain: domain, tpoint: tpoint, outline: outline, bbox: bbox, f4: f4, exeName: exeName,
          premolochText: premolochText, dimensionsText: dimensionsText, slurmText: slurmText, parseNamelist: parseNamelist};
})();
