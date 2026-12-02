/* moloch360 wizard - functions shared by the pages of the tabs. JavaScript ES5. */
var M360 = (function () {
  "use strict";
  function $(id) { return document.getElementById(id); }
  function get(k, d) { try { var v = window.localStorage.getItem(k); return v === null || v === undefined ? d : v; } catch (e) { return d; } }
  function set(k, v) { try { window.localStorage.setItem(k, v); } catch (e) {} }
  // key given in the address printed by wizard.sh (?key=...): kept for this browser tab, sent with every request
  function key() {
    var m = /[?&]key=([0-9A-Za-z]+)/.exec((window.location && window.location.search) || ""), k = "";
    try { if (m) window.sessionStorage.setItem("m360_key", m[1]); k = window.sessionStorage.getItem("m360_key") || ""; } catch (e) { k = m ? m[1] : ""; }
    return k;
  }
  function lang() {
    var l = String(get("lang", (window.navigator && window.navigator.language) || "en")).slice(0, 2);
    return l === "fr" || l === "it" ? l : "en";
  }
  function ajax(method, url, body, cb) {
    var x = new XMLHttpRequest();
    x.open(method, url, true);
    if (body) x.setRequestHeader("Content-Type", "application/json");
    if (key()) x.setRequestHeader("X-M360-Token", key());
    x.onload = function () { var o = null; try { o = JSON.parse(x.responseText); } catch (e) {} cb(x.status, o); };
    x.onerror = function () { cb(0, null); };
    x.send(body || null);
  }
  function texts(T) {            // puts the texts of the language in the elements with data-t
    var L = lang(), els = document.querySelectorAll("[data-t]"), i, k;
    document.documentElement.lang = L;
    for (i = 0; i < els.length; i++) { k = els[i].getAttribute("data-t"); els[i].textContent = (T[L] && T[L][k]) || T.en[k] || k; }
    return function (k) { return (T[L] && T[L][k]) || T.en[k] || k; };
  }
  function el(tag, cls, text) { var e = document.createElement(tag); if (cls) e.className = cls; if (text !== undefined) e.textContent = text; return e; }
  function fill(msg, arg) { return String(msg || "").replace("%s", arg === undefined ? "" : arg); }
  return {$: $, get: get, set: set, key: key, lang: lang, ajax: ajax, texts: texts, el: el, fill: fill};
})();
