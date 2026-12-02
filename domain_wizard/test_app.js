// Prova dell'interfaccia (www/app.js) senza browser, con un documento finto:  js test_app.js
// Controlla che il codice giri: avvio, modifica dei campi, mouse sulla carta, lettura di un premoloch.inp.
var bad = 0, els = {}, handlers = {win: {}}, store = {};
function ok(c, msg) { if (!c) { bad++; print("ERRORE: " + msg); } }
function noop() {}
var ctxNames = ["setTransform", "fillRect", "beginPath", "moveTo", "lineTo", "stroke", "fill", "closePath", "arc", "rect", "fillText"], ctx = {measureText: function (s) { return {width: 6 * String(s).length}; }}, q;
for (q = 0; q < ctxNames.length; q++) ctx[ctxNames[q]] = noop;
function El(id) {
  this.id = id; this.value = ""; this.checked = true; this.textContent = ""; this.style = {}; this.children = []; this.h = {};
  this.clientWidth = 900; this.clientHeight = 560; this.width = 0; this.height = 0;
}
Object.defineProperty(El.prototype, "id", {get: function () { return this._id; }, set: function (v) { this._id = v; if (v) els[v] = this; }});   // un elemento creato e poi nominato si ritrova con getElementById
Object.defineProperty(El.prototype, "innerHTML", {get: function () { return ""; }, set: function () { if (this.children) this.children = []; }});
El.prototype.addEventListener = function (n, f) { this.h[n] = f; };
El.prototype.appendChild = function (c) { this.children.push(c); };
El.prototype.removeChild = noop; El.prototype.click = noop; El.prototype.select = noop;
El.prototype.getContext = function () { return ctx; };
El.prototype.getBoundingClientRect = function () { return {left: 0, top: 0, width: 900, height: 560}; };
El.prototype.getAttribute = function () { return "title"; };
var document = {getElementById: function (id) { if (!els[id]) els[id] = new El(id); return els[id]; }, createElement: function () { return new El(""); },
                querySelectorAll: function () { return []; }, documentElement: {}, body: new El("body"), execCommand: noop};
var window = {localStorage: {getItem: function (k) { return k in store ? store[k] : null; }, setItem: function (k, v) { store[k] = v; }}, navigator: {language: "it-IT"},
              devicePixelRatio: 1, confirm: function () { return true; }, addEventListener: function (n, f) { handlers.win[n] = f; }, setTimeout: function (f) { f(); }};
function XMLHttpRequest() {}
XMLHttpRequest.prototype.open = function (m, u) { this.url = u; }; XMLHttpRequest.prototype.setRequestHeader = noop;
var savedDirs = null, posted = null, compiled = null, lastStatus = "";
XMLHttpRequest.prototype.send = function (b) {
  this.status = 200;
  if (this.url === "api/info") this.responseText = '{"base": "/dom", "script": "script/make_domain.sh", "configured": true}';
  else if (this.url === "api/model") this.responseText = '{"model": [{"key": "dtstep", "value": "60.", "type": "num", "doc": "time step"}, {"key": "nconvtype", "value": "2", "type": "num", "doc": "a | b"}, {"key": "nlana", "value": ".true.", "type": "bool", "doc": ""}]}';
  else if (this.url === "api/domains") this.responseText = '{"base": "/dom", "domains": [{"name": "vecchio", "grid": "342 x 338 x 60"}]}';
  else if (this.url.indexOf("api/domain?") === 0) this.responseText = '{"name": "vecchio", "args": {"rotated": "0", "clon": "2.11", "clat": "13.528", "dlat": "0.036", "dlon": "0.037", "nlon": "342", "nlat": "338", "nlev": "60", "nlevg": "13", "nodes": "3", "cpn": "32", "tasks": "80", "px": "10", "py": "8", "partition": "abc"}, "model": [{"key": "dtstep", "value": "45.", "type": "num", "doc": ""}, {"key": "nconvtype", "value": "3", "type": "num", "doc": ""}]}';
  else if (this.url === "api/model" || this.url === "api/modelsave") this.responseText = "{}";
  else if (this.url === "api/build") { posted = JSON.parse(b); this.responseText = '{"started": true}'; }
  else if (this.url === "api/compile") { compiled = JSON.parse(b); this.responseText = '{"started": true}'; }
  else if (this.url.indexOf("api/status") === 0) { lastStatus = this.url; this.responseText = '{"status": "ok", "log": "fatto"}'; }
  else this.responseText = read("www/world.json");
  this.onload();
};
load("www/common.js"); load("www/core.js"); load("www/app.js");
function S() { return window.MWAPP.state(); }
function set(id, v) { els[id].value = String(v); els[id].h.change(); }
function txt(id) { return els[id].textContent; }
// 1. avvio: dominio di prova sahel_4km, 6 nodi x 28 core, decomposizione automatica 14 x 12
ok(S().D.nlon === 646 && S().D.nlat === 458 && S().D.px === 14 && S().D.py === 12 && S().P.tasks === 168, "avvio: " + S().D.nlon + "x" + S().D.nlat + " " + S().D.px + "x" + S().D.py);
ok(txt("out_pre").indexOf("DLON=0.0375, DLAT=0.036") > 0, "premoloch: " + txt("out_pre"));
ok(txt("out_dim").indexOf("nprocsx=14, nprocsy=12") > 0 && txt("out_job").indexOf("--ntasks=168") > 0, "dimensions e job");
ok(els.result.children.length === 22, "tabella " + els.result.children.length);
ok(txt("cpubox").indexOf("6 nodi × 28 core = 168") === 0 && txt("cpubox").indexOf("14 × 12") > 0, "riquadro: " + txt("cpubox"));
ok(els.dlon.disabled && els.reskm.disabled && !els.dlat.disabled && els.reskm.value === "4.00", "risoluzione con DLAT: DLON e km non modificabili");
els.save_pre.h.click(); els.save_dim.h.click(); els.save_job.h.click();
var CMD = "script/make_domain.sh sahel_4km rotated=0 clon=4.9 clat=16.1 dlat=0.036 dlon=0.0375 nlon=646 nlat=458 nlev=60 nlevg=13 nodes=6 cpn=28 tasks=168 px=14 py=12 hrun=48 mode=nearest partition=slapis";
ok(txt("buildcmd") === CMD, "comando: " + txt("buildcmd"));
ok(txt("out_job").indexOf("EXE=${MOLOCH_EXE:-/dom/sahel_4km/bin/moloch_646x458x60_p14x12}") > 0, "job con la cartella del dominio");
// 1a. opzioni fisiche: tre valori dal server, dtstep proposto dalla griglia finche' non lo si cambia a mano
ok(els.phys.children.length === 3 && els.ph_nconvtype.value === "2" && els.ph_nlana.checked === true, "opzioni fisiche: " + els.phys.children.length);
ok(els.ph_dtstep.value === S().D.dtstep + ".", "dtstep proposto: " + els.ph_dtstep.value);
els.ph_nconvtype.value = "3"; els.ph_nlana.checked = false;
els.create.h.click();       // creare il dominio: solo i file, senza compilare
ok(posted && posted.name === "sahel_4km" && posted.compile === false && posted.params.nlon === 646 && posted.model.nconvtype === "3" && posted.model.nlana === ".false." && posted.model.dtstep === S().D.dtstep + "." && !posted.dirs && txt("createout").indexOf("fatto") > 0 && txt("createout").indexOf("dominio creato") === 0, "creazione: " + txt("createout") + JSON.stringify(posted && posted.model));
ok(els.buildsel.children.length === 1 && els.buildsel.children[0].textContent.indexOf("da compilare") > 0, "elenco per la compilazione: " + (els.buildsel.children[0] && els.buildsel.children[0].textContent));
els.buildsel.value = "vecchio"; document.getElementById("force").checked = false; els.build.h.click();       // compilare un dominio scelto dall'elenco
ok(compiled && compiled.name === "vecchio" && compiled.force === false && txt("buildout").indexOf("fatto") > 0, "compilazione: " + txt("buildout"));
ok(lastStatus === "api/status?name=vecchio", "stato: " + lastStatus);
els.ph_dtstep.value = "30."; els.ph_dtstep.h.change(); set("nlon", 646); ok(els.ph_dtstep.value === "30.", "dtstep cambiato a mano non viene riscritto");
els.phys_save.h.click(); ok(txt("phys_msg").length > 0, "salvataggio delle opzioni");
// 1b. dominio esistente: elenco e caricamento
ok(els.domlist.children.length === 1 && els.domlist.children[0].value === "vecchio", "elenco dei domini");
els.domlist.value = "vecchio"; els.domload.h.click();
ok(S().D.nlon === 342 && S().D.nlat === 338 && S().D.px === 10 && S().D.py === 8 && S().P.partition === "abc" && els.domname.value === "vecchio", "dominio caricato: " + S().D.nlon + "x" + S().D.nlat);
ok(els.phys.children.length === 2 && els.ph_dtstep.value === "45." && els.ph_nconvtype.value === "3", "opzioni del dominio caricato");
set("nlon", 646); set("nlat", 458); set("nodes", 6); set("cpn", 28); els.allcores.h.click(); set("clon", 4.9); set("clat", 16.1); set("partition", "slapis");
ok(els.ph_dtstep.value === "45.", "dtstep di un dominio caricato non viene riscritto");
set("domname", "nome sbagliato"); els.create.h.click(); ok(txt("createout").indexOf("non valido") > 0, "nome non valido"); set("domname", "sahel_4km");
// 2. 3 nodi x 32 core: 96 processi -> 12 x 8, punti aggiustati, quozienti pari
set("nodes", 3); set("cpn", 32); els.allcores.h.click();
ok(S().P.tasks === 96 && S().D.px === 12 && S().D.py === 8 && ((S().D.nlon - 2) / 12) % 2 === 0 && ((S().D.nlat - 2) / 8) % 2 === 0, "96 processi: " + S().D.px + "x" + S().D.py + " " + S().D.nlon + "x" + S().D.nlat);
ok(S().D.changed && txt("warn").length > 0, "avviso di aggiustamento");
ok(txt("cpubox").indexOf("3 nodi × 32 core = 96") === 0 && txt("cpubox").indexOf("12 × 8") > 0, "riquadro: " + txt("cpubox"));
// 3. decomposizione scelta a mano, risoluzione, dimensioni in km, griglia ruotata
set("decomp", "8x12"); ok(S().D.px === 8 && S().D.py === 12, "decomposizione a mano");
set("reskm", 2); ok(Math.abs(S().P.dlat - 0.036) < 1e-9, "km non modificabile se si usa DLAT");
set("resmode", "km"); ok(els.dlat.disabled && els.dlon.disabled && !els.reskm.disabled, "risoluzione in km: DLAT e DLON non modificabili");
set("reskm", 2); ok(Math.abs(S().P.dlat - 0.018) < 1e-9 && Math.abs(S().P.dlon - MW.autoDlon(0.018, S().P.clat, false)) < 1e-9 && els.dlat.value === "0.018", "risoluzione 2 km: " + S().P.dlat + " " + S().P.dlon);
set("resmode", "dlat"); set("dlat", 0.027); ok(els.reskm.value === "3.00" && els.reskm.disabled, "DLAT 0.027 -> 3 km: " + els.reskm.value);
set("wkm", 1000); ok(Math.abs(S().D.wkm - 1000) < 40, "larghezza " + S().D.wkm);
set("gridtype", "rot"); ok(S().D.rotated && Math.abs(S().D.x0 - 4.9) < 1e-9 && S().P.dlon === S().P.dlat, "griglia ruotata: " + S().D.x0);
set("tasks", 7); ok(S().D.px * S().D.py === 7 && els.decomp.children.length === 3, "numero primo di processi");
// 4. mouse: spostare il dominio, ridimensionarlo, spostare la carta, zoom
set("gridtype", "reg"); set("dlat", 0.036); set("nlon", 342); set("nlat", 338); set("tasks", 80);
var v = S().view, c0 = [S().P.clon, S().P.clat];
function at(lon, lat) { var k = S().view.k, kx = k * Math.cos(S().view.lat * Math.PI / 180); return {clientX: 450 + (lon - S().view.lon) * kx, clientY: 280 - (lat - S().view.lat) * k, preventDefault: noop, deltaY: -1}; }
els.map.h.mousedown(at(c0[0], c0[1])); handlers.win.mousemove(at(c0[0] + 2, c0[1] + 1)); handlers.win.mouseup();
ok(Math.abs(S().P.clon - c0[0] - 2) < 0.01 && Math.abs(S().P.clat - c0[1] - 1) < 0.01, "spostamento del dominio: " + S().P.clon + " " + S().P.clat);
var cn = MW.tpoint(S().D, S().D.nlon - 1, S().D.nlat - 1);
els.map.h.mousedown(at(cn[0], cn[1])); handlers.win.mousemove(at(cn[0] + 1, cn[1] + 1)); handlers.win.mouseup();
ok(S().P.nlon > 342 && S().P.nlat > 338 && (S().D.nlon - 2) % S().D.px === 0, "ridimensionamento: " + S().P.nlon + "x" + S().P.nlat + " -> " + S().D.nlon + "x" + S().D.nlat);
var l0 = S().view.lon; els.map.h.mousedown(at(l0 + 30, 40)); handlers.win.mousemove({clientX: 10, clientY: 10}); handlers.win.mouseup(); ok(S().view.lon !== l0, "spostamento della carta");
var k0 = S().view.k; els.map.h.wheel(at(0, 0)); ok(S().view.k > k0, "zoom");
els.world.h.click(); els.fit.h.click(); els.map.h.dblclick();
// 5. lingua, copia
els.lang.value = "en"; els.lang.h.change(); ok(els.result.children[0].textContent === "Grid points", "lingua");
els.copy_pre.h.click(); handlers.win.resize();
ok(!("mw_state" in store) && store.mw_domname === "sahel_4km", "all'avvio sempre il dominio di prova");
print(bad ? bad + " errori" : "interfaccia: tutte le prove superate");
