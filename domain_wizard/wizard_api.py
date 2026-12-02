# -*- coding: utf-8 -*-
"""Server side of the moloch360 wizard (pages in www/). Loaded by zarr_viewer/serve.py for the requests
under /wizard/api/. Only the Python standard library is used, so it works before anything is installed.

It never runs arbitrary commands: only make (ecrad, tools), script/make_domain.sh and the main.sh of a
domain, with names, numbers and directories checked here.

Protection: when the server is started by wizard.sh the variable M360_TOKEN holds a random key, shown in
the address printed at start; every request must carry it (header X-M360-Token). Without the variable
(server started by zarr_viewer/serve.sh) the requests are accepted as they are.

  GET  setup                      configuration, checks of every value, programs found, state of the builds
  POST setup   {values, lang, mkdir}       checks and writes config/moloch360.conf
  POST make    {target: ecrad|tools}       starts make; progress with  GET task
  GET  task                        state and last lines of the log of the task that is running or ended
  GET  domains                     domains found in DOMAIN_DIR
  GET  domain?name=N               parameters of a domain and its &model group
  GET  model                       &model group of the example of the package (values, types, descriptions)
  POST model   {name, values}      changes values of &model in the moloch360.inp of a domain
  POST build   {name, params, model, overwrite, compile}   creates a domain (make_domain.sh); with compile
                                    false only its files are written; progress with  GET status
  POST compile {name, force}       builds the model of an existing domain (make_domain.sh with its own values)
  GET  status?name=N               state of the creation of a domain
  GET  runinfo?name=N              what is needed to launch a run on a domain
  POST run     {name, ini, hours, mode, source, step, dir, label, run, grib2, zarr}   launches main.sh;
                                    mode "download" with source gfs | ifs | era5, or mode "local" with dir
  GET  ls?path=P                   subdirectories of a directory and the input files it holds (directory chooser)
  GET  runstatus?name=N&ini=I      log of the run and state of its Slurm jobs
"""
import glob
import hmac
import json
import os
import re
import shutil
import subprocess
import sys
import threading
from urllib.parse import urlparse, parse_qs

HERE = os.path.dirname(os.path.abspath(__file__))
M360 = os.path.dirname(HERE)                       # root of the package
SCRIPT = os.path.join(M360, "script", "make_domain.sh")
sys.dont_write_bytecode = True
sys.path.insert(0, M360)
import configure as C  # noqa: E402

NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$")
NUM = re.compile(r"^-?[0-9]{1,7}(\.[0-9]{1,6})?$")
VALUE = re.compile(r"^(\.true\.|\.false\.|-?[0-9]+(\.[0-9]*)?([eEdD][-+]?[0-9]+)?)$", re.I)
PATHRE = re.compile(r"^/[A-Za-z0-9_./-]{1,200}$")
KEYS = ("rotated", "clon", "clat", "dlat", "dlon", "nlon", "nlat", "nlev", "nlevg", "nodes", "cpn", "tasks", "px", "py", "hrun")
# values of &model that belong to a run, not to a domain: they are set in the "Run" tab
RUN_KEYS = ("hrun", "hist", "hist_full_res", "hbound", "hdiag", "mswshf", "mhfr", "hrst", "hback", "hspray")
TOOLS = ("premoloch", "postmoloch", "convert_shf_to_grib2", "read_grib2_write_metrogram", "raw2grib2", "grib2raw")
SOURCES = {"gfs": "GFS", "ifs": "IFS", "era5": "ERA5"}       # source of the input data -> first part of the file names
LOCK = threading.Lock()
task = {"proc": None, "name": "", "log": ""}       # one long job at a time: make or make_domain.sh


# ---------------------------------------------------------------- configuration
def conf():
    """Values of config/moloch360.conf with the directories left empty filled in; {} when it is missing."""
    c = C.read_conf(C.CONF)
    return C.defaults(c) if c else {}


def build_state(c):
    b = (c or C.defaults({}))["BUILD_DIR"]
    comp = (c or {}).get("COMPILER") or "ifort"
    ecrad = "ecrad_" + comp
    try:
        with open(os.path.join(M360, "config", "make.inc." + comp)) as f:
            m = re.search(r"^ECRAD_BUILD\s*=\s*(\S+)", f.read(), re.M)
            ecrad = m.group(1) if m else ecrad
    except (IOError, OSError):
        pass
    return {"ecrad": os.path.isfile(os.path.join(b, "ecrad", ecrad, "lib", "libradiation.a")),
            "tools": all(os.path.isfile(os.path.join(b, "bin", t)) for t in TOOLS), "dir": b}


def setup_state(lang="en"):
    T = C.messages(lang if lang in C.LANGS else "en")
    raw = C.read_conf(C.CONF)
    val = {k: raw.get(k, "") for k in C.KEYS}
    tools = []
    for t in C.TOOLS:
        p = shutil.which(t) or ""
        tools.append({"name": t, "path": p, "version": C.version(t) if p else ""})
    mods = [m for m in os.environ.get("LOADEDMODULES", "").split(":") if m]
    prop = {}
    if not raw:                                    # nothing configured yet: proposals, as configure.py does
        prop["COMPILER"] = "ifort" if shutil.which("ifort") else "gfortran" if shutil.which("gfortran") else "ifort"
        prop["ENV_SETUP"] = "module load " + " ".join(mods) if mods else ""
        prop["ECCODES"] = C.find_eccodes("")
    return {"configured": bool(raw), "file": C.CONF, "values": val, "proposal": prop, "checks": C.check(val) if raw else {},
            "tools": tools, "modules": mods, "build": build_state(conf()), "task": task_state(),
            "texts": {k: v for k, v in T.items() if k[:2] in ("w_", "k_", "p_", "c_", "i_")}}


def save_setup(req):
    val = req.get("values")
    if not isinstance(val, dict):
        return 400, {"error": "values"}
    out = {}
    for k in C.KEYS:
        v = str(val.get(k, "")).strip()
        if "\n" in v or '"' in v or len(v) > 300:
            return 400, {"error": "value", "key": k}
        if k not in ("COMPILER", "ENV_SETUP") and v and (not PATHRE.match(v) or ".." in v):
            return 400, {"error": "path", "key": k}
        out[k] = v.rstrip("/") if v.startswith("/") and len(v) > 1 else v
    if out["COMPILER"] not in ("ifort", "gfortran"):
        return 400, {"error": "value", "key": "COMPILER"}
    lib = C.ecc_ok(out["ECCODES"])
    out["ECCODES_LIB"] = lib if lib.endswith("lib64") else ""
    if req.get("mkdir") and out["INIT_DATA"] and not os.path.isdir(out["INIT_DATA"]):
        try:
            os.makedirs(out["INIT_DATA"])
        except OSError:
            pass
    lang = req.get("lang") if req.get("lang") in C.LANGS else "en"
    C.write_conf(out, lang)
    return 200, setup_state(lang)


# ---------------------------------------------------------------- long jobs
def task_state():
    p = task["proc"]
    st = "none" if p is None else "running" if p.poll() is None else "ok" if p.returncode == 0 else "failed"
    log = ""
    if task["log"]:
        try:
            with open(task["log"], errors="replace") as f:
                log = f.read()[-3000:]
        except (IOError, OSError):
            pass
    return {"name": task["name"], "status": st, "log": log, "file": task["log"]}


def busy():
    return task["proc"] is not None and task["proc"].poll() is None


def start(name, cmd, log, env=None):
    """Starts a job in the background with its output in log. Call with LOCK held."""
    os.makedirs(os.path.dirname(log), exist_ok=True)
    f = open(log, "w")
    proc = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env or dict(os.environ),
                            cwd=M360, start_new_session=True)
    f.close()
    task.update(proc=proc, name=name, log=log)
    threading.Thread(target=proc.wait, daemon=True).start()


def make(req):
    target = req.get("target")
    if target not in ("ecrad", "tools"):
        return 400, {"error": "target"}
    c = conf()
    if not c:
        return 409, {"error": "noconf"}
    with LOCK:
        if busy():
            return 409, {"error": "busy"}
        start(target, ["make", "-C", M360, target], os.path.join(c["BUILD_DIR"], "install_%s.log" % target))
    return 200, {"started": True}


# ---------------------------------------------------------------- namelists
def model_group(text):
    """(start, end) of the lines of the &model group in a moloch360.inp."""
    lines = text.split("\n")
    a = next((i for i, x in enumerate(lines) if x.strip().lower().startswith("&model")), -1)
    if a < 0:
        return lines, -1, -1
    b = next((i for i in range(a + 1, len(lines)) if lines[i].strip().lower() in ("&end", "/")), len(lines))
    return lines, a, b


def model_values(text):
    """Ordered [(key, value)] of the &model group."""
    lines, a, b = model_group(text)
    out = []
    for x in lines[a + 1:b] if a >= 0 else []:
        for m in re.finditer(r"([A-Za-z_][A-Za-z_0-9]*)\s*=\s*([^,!\s]+)", x.split("!")[0]):
            out.append((m.group(1).lower(), m.group(2)))
    return out


def model_docs(text):
    """Descriptions of the keys, from the comment lines '! key   description' of the example file."""
    docs, last = {}, None
    for x in text.split("\n"):
        m = re.match(r"^! ([a-z_0-9]+),?\s+(\S.*)$", x)
        if m:
            last = m.group(1)
            docs[last] = m.group(2).strip()
        elif last and re.match(r"^!\s{12,}\S", x):
            docs[last] += " | " + x[1:].strip()
        else:
            last = None
    return docs


def model_set(text, values):
    """Text with the given values written in the &model group; keys that are not there are left out."""
    lines, a, b = model_group(text)
    if a < 0:
        return text
    for i in range(a + 1, b):
        code, sep, rest = lines[i].partition("!")
        for k, v in values.items():
            code = re.sub(r"(?i)(\b%s\s*=\s*)[^,!\s]+" % re.escape(k), lambda m, v=v: m.group(1) + v, code)
        lines[i] = code + sep + rest
    return "\n".join(lines)


def clean_values(vals, allowed):
    out = {}
    if not isinstance(vals, dict):
        return None
    for k, v in vals.items():
        k, v = str(k).lower(), str(v).strip()
        if k not in allowed or not VALUE.match(v):
            return None
        out[k] = v
    return out


def example_text():
    with open(os.path.join(M360, "config", "moloch360.inp"), encoding="utf-8", errors="replace") as f:
        return f.read()


def model_info(text, keys_wanted):
    docs = model_docs(example_text())
    out = []
    for k, v in model_values(text):
        if (k in RUN_KEYS) == keys_wanted:
            out.append({"key": k, "value": v, "type": "bool" if v.lower() in (".true.", ".false.") else "num", "doc": docs.get(k, "")})
    return out


def read(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def write(path, text):
    with open(path + ".tmp", "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(path + ".tmp", path)


# ---------------------------------------------------------------- domains
def domain_dir(name):
    c = conf()
    return os.path.join((c or C.defaults({}))["DOMAIN_DIR"], name)


def domain_info(name):
    dom = domain_dir(name)
    info = {"name": name, "dir": dom, "args": {}, "exe": "", "ready": False, "status": "none"}
    try:
        for line in read(os.path.join(dom, "domain.txt")).split("\n"):
            k, _, v = line.partition(": ")
            if k == "arguments":
                info["args"] = dict(a.split("=", 1) for a in v.split() if "=" in a)
            elif k == "executable":
                info["exe"] = v.strip()
            elif k in ("grid", "decomposition", "created"):
                info[k] = v.strip()
    except (IOError, OSError):
        return None
    info["ready"] = bool(info["exe"]) and os.path.isfile(os.path.join(dom, info["exe"])) and os.path.isfile(os.path.join(dom, "scripts", "main.sh"))
    try:
        info["status"] = read(os.path.join(dom, "log", "build.status")).strip() or "none"
    except (IOError, OSError):
        pass
    return info


def domains():
    c = conf()
    base = (c or C.defaults({}))["DOMAIN_DIR"]
    out = []
    for p in sorted(glob.glob(os.path.join(base, "*", "domain.txt"))):
        d = domain_info(os.path.basename(os.path.dirname(p)))
        if d:
            out.append(d)
    return {"base": base, "domains": out}


def status(name):
    dom = domain_dir(name)
    out = {"status": "none", "log": "", "dir": dom}
    try:
        out["status"] = read(os.path.join(dom, "log", "build.status")).strip() or "none"
        out["log"] = read(os.path.join(dom, "log", "wizard.log"))[-4000:]
    except (IOError, OSError):
        pass
    return out


def set_model(req):
    name = req.get("name")
    if not isinstance(name, str) or not NAME.match(name):
        return 400, {"error": "name"}
    inp = os.path.join(domain_dir(name), "config", "moloch360.inp")
    if not os.path.isfile(inp):
        return 404, {"error": "nodomain"}
    text = read(inp)
    vals = clean_values(req.get("values"), [k for k, _ in model_values(text) if k not in RUN_KEYS])
    if vals is None:
        return 400, {"error": "values"}
    write(inp, model_set(text, vals))
    return 200, {"model": model_info(read(inp), False)}


def build(req):
    name, params = req.get("name"), req.get("params")
    if not isinstance(name, str) or not NAME.match(name):
        return 400, {"error": "name"}
    if not isinstance(params, dict):
        return 400, {"error": "params"}
    c = conf()
    if not c:
        return 409, {"error": "noconf"}
    args = []
    for k in KEYS:
        if k in params:
            v = str(params[k])
            if not NUM.match(v) and not (k == "dlon" and v == ""):
                return 400, {"error": "value of " + k}
            args.append("%s=%s" % (k, v))
    mode, part = str(params.get("mode", "nearest")), str(params.get("partition", ""))
    if mode not in ("nearest", "up", "down") or not re.match(r"^[A-Za-z0-9_.-]{0,40}$", part):
        return 400, {"error": "mode or partition"}
    args += ["mode=" + mode] + (["partition=" + part] if part else [])
    example = example_text()
    vals = clean_values(req.get("model") or {}, [k for k, _ in model_values(example) if k not in RUN_KEYS])
    if vals is None:
        return 400, {"error": "model"}
    dom = domain_dir(name)
    with LOCK:
        if busy() or os.path.isdir(os.path.join(dom, ".lock")):
            return 409, {"error": "busy"}
        if os.path.exists(os.path.join(dom, "domain.txt")) and not req.get("overwrite"):
            return 409, {"error": "exists", "dir": dom}
        os.makedirs(os.path.join(dom, "log"), exist_ok=True)
        os.makedirs(os.path.join(dom, "config"), exist_ok=True)
        # make_domain.sh keeps the &model group of a moloch360.inp that is already there: the physical
        # options chosen on the page are written in it (for a new domain, starting from the example)
        inp = os.path.join(dom, "config", "moloch360.inp")
        if vals:
            write(inp, model_set(read(inp) if os.path.isfile(inp) else example, vals))
        write(os.path.join(dom, "log", "build.status"), "running\n")
        env = dict(os.environ)
        env.pop("FORCE", None)
        env.pop("NOBUILD", None)
        if req.get("compile") is False:
            env["NOBUILD"] = "1"
        start("domain " + name, ["bash", SCRIPT, name] + args, os.path.join(dom, "log", "wizard.log"), env)
    return 200, {"started": True, "dir": dom}


def compile_domain(req):
    """Builds the model of a domain that exists: make_domain.sh again with the values written in its domain.txt
    (the files are written again as they are, the &model group of its moloch360.inp is kept)."""
    name = req.get("name")
    if not isinstance(name, str) or not NAME.match(name):
        return 400, {"error": "name"}
    if not conf():
        return 409, {"error": "noconf"}
    d = domain_info(name)
    if not d or not d["args"]:
        return 404, {"error": "nodomain"}
    args = []
    for k, v in d["args"].items():
        if k in KEYS and (NUM.match(v) or (k == "dlon" and v == "")):
            args.append("%s=%s" % (k, v))
        elif (k == "mode" and v in ("nearest", "up", "down")) or (k == "partition" and re.match(r"^[A-Za-z0-9_.-]{1,40}$", v)):
            args.append("%s=%s" % (k, v))
        else:
            return 400, {"error": "value of " + k}
    dom = d["dir"]
    with LOCK:
        if busy() or os.path.isdir(os.path.join(dom, ".lock")):
            return 409, {"error": "busy"}
        write(os.path.join(dom, "log", "build.status"), "running\n")
        env = dict(os.environ)
        env.pop("NOBUILD", None)
        env.pop("FORCE", None)
        if req.get("force"):
            env["FORCE"] = "1"
        start("domain " + name, ["bash", SCRIPT, name] + args, os.path.join(dom, "log", "wizard.log"), env)
    return 200, {"started": True, "dir": dom}


# ---------------------------------------------------------------- runs
def run_dir(name, ini):
    return os.path.join(conf()["RUN_DIR"], "%s_%s" % (name, ini))


def post_formats(text):
    out = {}
    for k in ("GRIB2", "ZARR"):
        m = re.search(r"(?im)^\s*OUTPUT_FORMAT_%s\s*=\s*\.(T|F|TRUE|FALSE)\." % k, text)
        out[k.lower()] = bool(m) and m.group(1).upper().startswith("T")
    return out


def post_fields(text):
    """Names of the output fields that are switched on, from the comments of the flags of postmoloch.inp."""
    out = []
    for m in re.finditer(r"(?im)^\s*I[SPZ]FLAG\(\s*\d+\s*\)\s*=\s*([0-9]+)\s*,?\s*!\s*(.+)$", text):
        if m.group(1) != "0":
            out.append(m.group(2).strip())
    return out


def run_info(name):
    c = conf()
    d = domain_info(name) if c else None
    if not d:
        return None
    dom = d["dir"]
    init = c.get("INIT_DATA", "")
    info = {"domain": d, "run": [], "formats": {}, "fields": [], "data": {}, "runs": [], "init_data": init, "caps": capabilities(c)}
    try:
        info["run"] = model_info(read(os.path.join(dom, "config", "moloch360.inp")), True)
        post = read(os.path.join(dom, "config", "postmoloch.inp"))
        info["formats"], info["fields"] = post_formats(post), post_fields(post)
    except (IOError, OSError):
        pass
    for src, prefix in SOURCES.items():                 # dates already on disk, for each source
        info["data"][src] = []
        for p in sorted(glob.glob(os.path.join(init, prefix, "[0-9]" * 10)), reverse=True)[:400]:
            hours = sorted(int(f[-9:-6]) for f in os.listdir(p) if re.match(r"^%s_[0-9]{10}\+[0-9]{3}\.grib2$" % prefix, f))
            if hours:
                info["data"][src].append({"ini": os.path.basename(p), "hours": hours[-1], "step": hours[1] - hours[0] if len(hours) > 1 else 0})
    for p in sorted(glob.glob(os.path.join(c["RUN_DIR"], name + "_" + "[0-9]" * 10)), reverse=True)[:100]:
        info["runs"].append(os.path.basename(p)[-10:])
    return info


CAPS = {}


def capabilities(c):
    """What the other sources need: Python with numpy and numcodecs (ERA5, IFS), ecCodes with libaec (IFS)."""
    if not CAPS:
        py = os.path.join(M360, "zarr_viewer", "venv", "bin", "python")
        py = py if os.path.isfile(py) else "python3"
        try:
            CAPS["python"] = subprocess.call([py, "-c", "import numpy, numcodecs"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=60) == 0
        except (OSError, subprocess.SubprocessError):
            CAPS["python"] = False
    aec = False
    for f in ("include/eccodes_config.h", "lib/pkgconfig/eccodes.pc"):
        try:
            aec = aec or bool(re.search(r"HAVE_AEC[ =]*1", read(os.path.join(c.get("ECCODES", ""), f))))
        except (IOError, OSError):
            pass
    return {"python": CAPS["python"], "aec": aec}


def listdir(path):
    """Subdirectories of a directory and the input files in it: used by the page to choose a directory."""
    path = (path or "/").rstrip("/") or "/"
    if not (path == "/" or PATHRE.match(path)) or ".." in path or not os.path.isdir(path):
        return None
    dirs, files = [], []
    try:
        for n in sorted(os.listdir(path)):
            if n.startswith("."):
                continue
            if os.path.isdir(os.path.join(path, n)):
                dirs.append(n)
            elif re.match(r"^(GFS|IFS|ERA5)_[0-9]{10}\+[0-9]{3}\.grib2$", n):
                files.append(n)
    except OSError:
        return None
    inis = sorted(set(f.split("_")[1][:10] for f in files))
    return {"path": path, "parent": os.path.dirname(path) if path != "/" else "", "dirs": dirs[:500], "files": len(files),
            "first": files[:1], "ini": inis}


def run(req):
    name, ini = req.get("name"), str(req.get("ini", ""))
    if not isinstance(name, str) or not NAME.match(name) or not re.match(r"^[0-9]{10}$", ini):
        return 400, {"error": "name or date"}
    try:
        hours = int(req.get("hours"))
    except (TypeError, ValueError):
        return 400, {"error": "hours"}
    if hours < 3 or hours % 3 or hours > 384:
        return 400, {"error": "hours"}
    d = domain_info(name) if conf() else None
    if not d or not d["ready"]:
        return 409, {"error": "nodomain"}
    dom = d["dir"]
    grib2, zarr = bool(req.get("grib2")), bool(req.get("zarr"))
    if not grib2 and not zarr:
        return 400, {"error": "format"}
    inp, post = read(os.path.join(dom, "config", "moloch360.inp")), read(os.path.join(dom, "config", "postmoloch.inp"))
    vals = clean_values(req.get("run") or {}, [k for k in RUN_KEYS if k != "hrun"])
    if vals is None:
        return 400, {"error": "run"}
    env = dict(os.environ)
    for k in ("GFS_DIR", "INPUT_DIR", "SOURCE", "STEP"):
        env.pop(k, None)
    try:
        step = int(req.get("step", 3))
    except (TypeError, ValueError):
        return 400, {"error": "step"}
    if step not in (1, 3, 6, 12) or hours % step:
        return 400, {"error": "step"}
    env["STEP"] = str(step)
    if req.get("mode", "download") == "local":
        g = str(req.get("dir", "")).rstrip("/")
        if not PATHRE.match(g) or ".." in g or not os.path.isdir(g):
            return 400, {"error": "dir"}
        if not any(os.path.isfile(os.path.join(g, "%s_%s+000.grib2" % (p, ini))) for p in SOURCES.values()):
            return 400, {"error": "nofiles"}
        env["INPUT_DIR"] = g
    else:
        source = req.get("source", "gfs")
        if source not in SOURCES or (source == "ifs" and step % 3):
            return 400, {"error": "source"}
        env["SOURCE"] = source
    label = str(req.get("label") or name)
    if not re.match(r"^[A-Za-z0-9_-]{1,40}$", label):
        return 400, {"error": "label"}
    rd = run_dir(name, ini)
    with LOCK:
        if busy():
            return 409, {"error": "busy"}
        if os.path.isdir(os.path.join(rd, "model")) and not req.get("overwrite"):
            return 409, {"error": "exists", "dir": rd}
        os.makedirs(os.path.join(rd, "config"), exist_ok=True)
        # the run has its own copy of the input files: the values of the run and the output formats go there,
        # the files of the domain are not touched (main.sh copies only the files that are missing)
        write(os.path.join(rd, "config", "moloch360.inp"), model_set(inp, vals))
        for k, on in (("GRIB2", grib2), ("ZARR", zarr)):
            post = re.sub(r"(?im)^(\s*OUTPUT_FORMAT_%s\s*=\s*)\.\w+\." % k, lambda m, on=on: m.group(1) + (".T." if on else ".F."), post)
        write(os.path.join(rd, "config", "postmoloch.inp"), post)
        env["STEPS"] = "gfs pre model post zarr" if zarr else "gfs pre model post"
        logdir = os.path.join(dom, "log", os.path.basename(rd))
        start("run %s %s" % (name, ini), ["bash", os.path.join(dom, "scripts", "main.sh"), ini, str(hours), rd, label],
              os.path.join(logdir, "wizard_run.log"), env)
    return 200, {"started": True, "dir": rd}


def run_status(name, ini):
    c = conf()
    d = domain_info(name) if c else None
    if not d:
        return None
    rd = run_dir(name, ini)
    logdir = os.path.join(d["dir"], "log", os.path.basename(rd))
    out = {"dir": rd, "logdir": logdir, "log": "", "jobs": [], "launching": busy() and task["name"] == "run %s %s" % (name, ini),
           "grib2": len(glob.glob(os.path.join(rd, "post", "grib2", "*.grib2"))), "zarr": [], "state": "none"}
    try:
        out["log"] = read(os.path.join(logdir, "main.log"))[-4000:]
    except (IOError, OSError):
        try:
            out["log"] = read(os.path.join(logdir, "wizard_run.log"))[-4000:]
        except (IOError, OSError):
            pass
    ids = re.findall(r"\[(model|post|zarr)\] job (\d+)", out["log"])
    last = {}
    for step, jid in ids:                               # the last launch wins
        last[step] = jid
    queue = {}
    if last and shutil.which("squeue"):
        try:
            res = subprocess.run(["squeue", "-h", "-j", ",".join(last.values()), "-o", "%i %T"], stdout=subprocess.PIPE,
                                 stderr=subprocess.DEVNULL, timeout=20).stdout.decode("utf-8", "replace")
            queue = dict(x.split()[:2] for x in res.splitlines() if len(x.split()) >= 2)
        except (OSError, subprocess.SubprocessError):
            pass
    for step in ("model", "post", "zarr"):
        if step in last:
            jid, tail = last[step], ""
            for f in glob.glob(os.path.join(logdir, "slurm_%s_%s.out" % (step, jid))):
                tail = read(f)[-600:]
            # a job that has left the queue has a log; while the log is not there yet (shared disk) it is
            # reported as "ending"; when the step before failed, Slurm never starts it
            st = queue.get(jid, "").lower() or ("done" if tail else "ending")
            if st == "done" and re.search(r"(?i)\berror\b|ERRORE|exit code: [1-9]", tail):
                st = "failed"
            if st == "ending" and out["jobs"] and out["jobs"][-1]["state"] in ("failed", "cancelled"):
                st = "cancelled"
            out["jobs"].append({"step": step, "id": jid, "state": st, "tail": tail})
    out["zarr"] = [os.path.basename(p) for p in glob.glob(os.path.join(c["ZARR_WWW"], "data", "moloch_%s_*.zarr" % ini))]
    if out["launching"]:
        out["state"] = "launching"
    elif "ERRORE" in out["log"] and not out["jobs"]:
        out["state"] = "failed"
    elif out["jobs"]:
        states = [j["state"] for j in out["jobs"]]
        out["state"] = "failed" if "failed" in states else "running" if any(s in ("pending", "running", "configuring", "completing", "ending") for s in states) else "done"
    return out


# ---------------------------------------------------------------- requests
def reply(h, code, obj):
    body = json.dumps(obj).encode("utf-8")
    h.send_response(code)
    h.send_header("Content-Type", "application/json; charset=utf-8")
    h.send_header("Content-Length", str(len(body)))
    h.send_header("Cache-Control", "no-store")
    h.end_headers()
    h.wfile.write(body)


def handle(h, method):
    url = urlparse(h.path)
    what = url.path[len("/wizard/api/"):]
    q = {k: v[0] for k, v in parse_qs(url.query).items()}
    token = os.environ.get("M360_TOKEN", "")
    if token and not hmac.compare_digest((h.headers.get("X-M360-Token") or "").encode("utf-8"), token.encode("utf-8")):
        return reply(h, 403, {"error": "token"})
    name = q.get("name", "")
    if method == "GET":
        if what == "setup":
            return reply(h, 200, setup_state(q.get("lang", "en")))
        if what == "task":
            return reply(h, 200, dict(task_state(), build=build_state(conf())))
        if what == "domains":
            return reply(h, 200, domains())
        if what == "model":
            return reply(h, 200, {"model": model_info(example_text(), False)})
        if what == "info":                       # kept for the page of the domain: where the domains are
            c = conf()
            return reply(h, 200, {"base": (c or C.defaults({}))["DOMAIN_DIR"], "script": "script/make_domain.sh", "configured": bool(c)})
        if what == "ls":
            r = listdir(q.get("path", ""))
            return reply(h, 200, r) if r else reply(h, 400, {"error": "path"})
        if what in ("domain", "status", "runinfo", "runstatus"):
            if not NAME.match(name):
                return reply(h, 400, {"error": "name"})
            if what == "status":
                return reply(h, 200, status(name))
            if what == "domain":
                d = domain_info(name)
                if not d:
                    return reply(h, 404, {"error": "nodomain"})
                try:
                    d["model"] = model_info(read(os.path.join(d["dir"], "config", "moloch360.inp")), False)
                except (IOError, OSError):
                    d["model"] = []
                return reply(h, 200, d)
            if what == "runinfo":
                r = run_info(name)
                return reply(h, 200, r) if r else reply(h, 404, {"error": "nodomain"})
            if not re.match(r"^[0-9]{10}$", q.get("ini", "")):
                return reply(h, 400, {"error": "date"})
            r = run_status(name, q["ini"])
            return reply(h, 200, r) if r else reply(h, 404, {"error": "nodomain"})
    if method == "POST" and what in ("setup", "make", "model", "build", "compile", "run"):
        try:
            n = int(h.headers.get("Content-Length", "0"))
            if n <= 0 or n > 20000 or "json" not in (h.headers.get("Content-Type") or ""):
                return reply(h, 400, {"error": "request"})
            req = json.loads(h.rfile.read(n).decode("utf-8"))
            if not isinstance(req, dict):
                return reply(h, 400, {"error": "request"})
        except (ValueError, UnicodeDecodeError):
            return reply(h, 400, {"error": "request"})
        code, obj = {"setup": save_setup, "make": make, "model": set_model, "build": build, "compile": compile_domain, "run": run}[what](req)
        return reply(h, code, obj)
    return reply(h, 404, {"error": "not found"})
