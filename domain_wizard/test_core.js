// Prove di core.js con la shell JavaScript del server:  js test_core.js   (dalla cartella del wizard)
load("www/core.js");
var bad = 0;
function ok(c, msg) { if (!c) { bad++; print("ERRORE: " + msg); } }
function near(a, b, tol, msg) { ok(Math.abs(a - b) <= tol, msg + " (" + a + " invece di " + b + ")"); }
// 1. dominio di riferimento di Niamey: deve ridare premoloch.inp e dimensions.inc installati
var d = MW.domain({rotated: false, clon: 2.11, clat: 13.528, dlat: 0.036, dlon: MW.autoDlon(0.036, 13.528, false), nlon: 342, nlat: 338, nlev: 60,
                   nodes: 3, cpn: 32, tasks: 80, px: 0, py: 0, mode: "nearest", hrun: 48});
ok(d.px === 10 && d.py === 8, "decomposizione 10x8: " + d.px + "x" + d.py);
ok(d.nlon === 342 && d.nlat === 338, "punti 342x338: " + d.nlon + "x" + d.nlat);
near(d.dlon, 0.037, 1e-9, "DLON"); near(d.alon0, -4.1985, 1e-9, "ALON0"); near(d.alat0, 7.444, 1e-9, "ALAT0");
ok(d.perNode.join("/") === "27/27/26", "processi per nodo " + d.perNode.join("/"));
near(d.elapsed, 1056, 1, "durata stimata della corsa di riferimento"); ok(d.dtstep === 45, "dtstep " + d.dtstep);
ok(MW.exeName(d) === "moloch_342x338x60_p10x8", MW.exeName(d));
print(MW.premolochText(d)); print(MW.dimensionsText(d, 13)); print(MW.slurmText(d, "slapis"));
// 2. regola dei punti
ok(MW.adjust(338, 12, "nearest") === 338 && MW.adjust(340, 10, "nearest") === 342 && MW.adjust(336, 8, "up") === 338 && MW.adjust(336, 8, "down") === 322, "adjust");
var t, n, pp, k;
for (t = 1; t <= 200; t++) { pp = MW.pairs(t); for (k = 0; k < pp.length; k++) { n = MW.adjust(300, pp[k][0], "nearest"); ok((n - 2) % (2 * pp[k][0]) === 0 && n >= 2 * pp[k][0] + 2, "regola " + t); ok(pp[k][0] * pp[k][1] === t, "coppie"); } }
// 3. rotazione: andata e ritorno, e confronto con valori calcolati a parte (formula di rot_grid)
var x0 = 10.5, y0 = 44.2, i, j, g, r;
for (i = -20; i <= 20; i += 5) for (j = -15; j <= 15; j += 5) { g = MW.rot(x0, y0, i, j); r = MW.antirot(x0, y0, g[0], g[1]); near(r[0], i, 1e-5, "antirot x"); near(r[1], j, 1e-5, "antirot y"); }
g = MW.rot(x0, y0, 0, 0); near(g[0], 10.5, 1e-9, "centro lon"); near(g[1], 44.2, 1e-9, "centro lat");
g = MW.rot(x0, y0, 0, 5); near(g[1], 49.2, 1e-9, "meridiano centrale");
g = MW.rot(0, 0, 3, 4); ok(g[0] === 3 && g[1] === 4, "griglia non ruotata");
// 4. dominio ruotato: il centro geografico e' il centro di rotazione; il testo letto ridà le stesse scelte
d = MW.domain({rotated: true, clon: 11, clat: 43.5, dlat: 0.0225, dlon: 0.0225, nlon: 400, nlat: 380, nlev: 60, nodes: 2, cpn: 32, tasks: 64, px: 0, py: 0, mode: "nearest", hrun: 24});
g = MW.tpoint(d, (d.nlon - 1) / 2, (d.nlat - 1) / 2); near(g[0], 11, 1e-3, "centro ruotato lon"); near(g[1], 43.5, 1e-3, "centro ruotato lat");
ok((d.nlon - 2) % d.px === 0 && (d.nlat - 2) % d.py === 0 && d.px * d.py === 64, "regola dominio ruotato " + d.nlon + "x" + d.nlat + " " + d.px + "x" + d.py);
var p = MW.parseNamelist("&PARAM_PREMOLOCH\n" + MW.premolochText(d) + "\n&END ! NLON=1");
ok(p && p.rotated && p.nlon === d.nlon && p.nlat === d.nlat, "lettura namelist"); near(p.clon, 11, 1e-3, "namelist clon"); near(p.clat, 43.5, 1e-3, "namelist clat");
p = MW.parseNamelist(" NLON=342, NLAT=338, NLEV=60,\n DLON=0.037, DLAT=0.036,\n X0=0., Y0=0.,\n ALON0=-8.0, ALAT0=5.8, A0=0.5");
ok(p && !p.rotated, "namelist non ruotata"); near(p.clon, -1.6915, 1e-4, "clon"); near(p.clat, 11.884, 1e-4, "clat");
var b = MW.bbox(MW.domain({rotated: false, clon: p.clon, clat: p.clat, dlat: 0.036, dlon: 0.037, nlon: 342, nlat: 338, nlev: 60, nodes: 3, cpn: 32, tasks: 80, px: 10, py: 8, mode: "nearest"}));
near(b.w, -8.0, 1e-3, "bbox ovest"); near(b.e, 4.617, 1e-3, "bbox est"); near(b.s, 5.818, 1e-3, "bbox sud"); near(b.n, 17.95, 1e-3, "bbox nord");
print(bad ? bad + " errori" : "tutte le prove superate");
