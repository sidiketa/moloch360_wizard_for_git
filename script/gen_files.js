// Scrive su standard output uno dei file di un dominio, con gli stessi calcoli della pagina (www/core.js).
// uso:  js gen_files.js /percorso/di/core.js COSA chiave=valore ...
//   COSA: pre (premoloch.inp), dim (dimensions.inc), job (moloch_job.sh), info (riga di riepilogo)
//   chiavi: rotated clon clat dlat dlon nlon nlat nlev nlevg nodes cpn tasks px py mode hrun partition bindir
load(arguments[0]);
var what = arguments[1], a = {rotated: "0", clon: "2.11", clat: "13.528", dlat: "0.036", dlon: "", nlon: "342", nlat: "338", nlev: "60", nlevg: "13",
    nodes: "3", cpn: "32", tasks: "80", px: "0", py: "0", mode: "nearest", hrun: "48", partition: "slapis", bindir: ""}, i, kv;
for (i = 2; i < arguments.length; i++) {
  kv = String(arguments[i]).split("=");
  if (kv.length !== 2 || !a.hasOwnProperty(kv[0])) { print("ERRORE: argomento non valido: " + arguments[i]); quit(2); }
  a[kv[0]] = kv[1];
}
function n(k, lo, hi, integer) {
  var v = Number(a[k]);
  if (!isFinite(v) || v < lo || v > hi || (integer && v !== Math.floor(v))) { print("ERRORE: valore non valido per " + k + ": " + a[k]); quit(2); }
  return v;
}
var p = {rotated: a.rotated === "1" || a.rotated === "true", clon: n("clon", -180, 180), clat: n("clat", -85, 85), dlat: n("dlat", 0.001, 4),
         nlon: n("nlon", 4, 20000, true), nlat: n("nlat", 4, 20000, true), nlev: n("nlev", 2, 400, true),
         nodes: n("nodes", 1, 10000, true), cpn: n("cpn", 1, 1024, true), tasks: n("tasks", 1, 1000000, true),
         px: n("px", 0, 100000, true), py: n("py", 0, 100000, true), mode: a.mode, hrun: n("hrun", 1, 100000)};
var nlevg = n("nlevg", 1, 13, true);
if (p.mode !== "nearest" && p.mode !== "up" && p.mode !== "down") { print("ERRORE: mode deve essere nearest, up o down"); quit(2); }
if (!/^[A-Za-z0-9_.-]+$/.test(a.partition) || !/^[A-Za-z0-9_.\/-]*$/.test(a.bindir)) { print("ERRORE: partition o bindir non validi"); quit(2); }
p.dlon = a.dlon === "" ? MW.autoDlon(p.dlat, p.clat, p.rotated) : n("dlon", 0.001, 4);
var d = MW.domain(p), bb = MW.bbox(d);
if (what === "pre") print(MW.premolochText(d, nlevg).replace(/\n$/, ""));
else if (what === "dim") print(MW.dimensionsText(d, nlevg).replace(/\n$/, ""));
else if (what === "job") print(MW.slurmText(d, a.partition, a.bindir).replace(/\n$/, ""));
else if (what === "info") print([d.nlon, d.nlat, d.nlev, nlevg, d.px, d.py, MW.exeName(d), d.dtstep, p.nodes, p.tasks, p.cpn, a.partition, Math.floor(bb.w) - 3, Math.ceil(bb.e) + 3, Math.max(-90, Math.floor(bb.s) - 3), Math.min(90, Math.ceil(bb.n) + 3)].join(" "));
else { print("ERRORE: COSA deve essere pre, dim, job o info"); quit(2); }
