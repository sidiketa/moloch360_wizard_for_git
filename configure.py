#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""moloch360 - guided configuration: the first step after getting the package.

usage:  python3 configure.py [--lang en|fr|it] [--yes] [--set KEY=VALUE ...]

It looks for the compilers, MPI, ecCodes and the other programs on this system, proposes what it finds,
asks the rest (data directories are left to you), and writes config/moloch360.conf, the file read by the
Makefile and by all the scripts. It can be run again at any time: the present values are proposed and the
old file is kept as config/moloch360.conf.old.

  --lang     language of the questions (default: from the LANG variable, else English)
  --yes      no questions: accept what is found or already configured (for automatic installations)
  --set      give a value from the command line, e.g. --set STATIC_DATA=/data/geo (it becomes the proposal)

configure.sh does the same with bash only. The texts are in config/configure_messages.txt.
"""
import datetime
import io
import glob
import os
import re
import shutil
import subprocess
import sys
import textwrap

HOME = os.path.dirname(os.path.abspath(__file__))
CONF = os.path.join(HOME, "config", "moloch360.conf")
KEYS = ["COMPILER", "ENV_SETUP", "ECCODES", "ECCODES_LIB", "STATIC_DATA", "ECRAD_CLIM", "INIT_DATA",
        "DOMAIN_DIR", "RUN_DIR", "ZARR_WWW", "BUILD_DIR"]
TOOLS = ["make", "ifort", "gfortran", "mpif90", "mpirun", "codes_info", "sbatch", "js", "wgrib2", "curl", "python3"]
CLIM = ["ecrad_aerosol_cams_3d_climatology_47r1.txt", "ecrad_greenhouse_gas_climatology_46r1.txt"]
YES = ("y", "yes", "o", "oui", "s", "si", "sì")
LANGS = ("en", "fr", "it")


def messages(lang):
    col = LANGS.index(lang) + 1
    t = {}
    with open(os.path.join(HOME, "config", "configure_messages.txt"), encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("|")
            if len(p) == 4 and not line.startswith("#"):
                t[p[0]] = p[col]
    return t


def run(cmd):
    """First line of the output of a command, empty if it fails."""
    try:
        out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=20).stdout.decode("utf-8", "replace")
    except (OSError, subprocess.SubprocessError):
        return ""
    lines = [x.strip() for x in out.splitlines() if x.strip()]
    return lines[0] if lines else ""


def version(tool):
    arg = {"js": None, "wgrib2": None, "codes_info": "-v"}.get(tool, "--version")
    return run([tool, arg])[:70] if arg else ""


def read_conf(path):
    c = {}
    try:
        with open(path, encoding="utf-8") as f:
            for line in f:
                m = re.match(r"^([A-Z_0-9]+)=(.*)$", line.strip())
                if m:
                    c[m.group(1)] = m.group(2).strip().strip('"')
    except (IOError, OSError):
        pass
    return c


def ecc_ok(d):
    """Library directory of an ecCodes installation with the Fortran interface, or empty."""
    if not d or not os.path.isfile(os.path.join(d, "include", "eccodes.mod")):
        return ""
    for lib in ("lib", "lib64"):
        if glob.glob(os.path.join(d, lib, "libeccodes_f90.*")):
            return os.path.join(d, lib)
    return ""


def ecc_compiler(d):
    """Compiler that wrote eccodes.mod: gfortran module files are gzip files, the Intel ones are not."""
    try:
        with open(os.path.join(d, "include", "eccodes.mod"), "rb") as f:
            return "gfortran" if f.read(2) == b"\x1f\x8b" else "ifort"
    except (IOError, OSError):
        return ""


def find_eccodes(first):
    cand = [first, os.environ.get("ECCODES_DIR", ""), os.environ.get("ECCODES", ""), os.environ.get("ECCODES_ROOT", "")]
    for tool in ("codes_info", "grib_ls"):
        p = shutil.which(tool)
        if p:
            cand.append(os.path.dirname(os.path.dirname(os.path.realpath(p))))
    for pat in ("/opt/eccodes*", "/usr/local/eccodes*", "/usr/local", "/usr"):
        cand += sorted(glob.glob(pat))
    for d in cand:
        if ecc_ok(d):
            return d
    return ""


def defaults(val):
    """Working directories as the scripts see them: empty = inside the package."""
    d = dict(val)
    for k, sub in (("DOMAIN_DIR", "domain"), ("RUN_DIR", "run"), ("ZARR_WWW", "zarr_viewer/www"), ("BUILD_DIR", "build")):
        d[k] = d.get(k) or os.path.join(HOME, sub)
    return d


def conf_text(val, T, date):
    """Text of config/moloch360.conf; T = texts of the comments (may be empty)."""
    def comment(key, *a):
        return "# %s\n" % (T[key] % a if a else T[key]) if key in T else ""

    out = comment("c_head1", date) + comment("c_head2") + comment("c_head3") + comment("c_head4") + "\n"
    for k in KEYS:
        v = val.get(k, "")
        if k == "ECCODES_LIB" and not v:
            continue
        if k == "DOMAIN_DIR":
            out += comment("c_dirs") + "\n"
        out += comment("c_" + k) + "%s=%s\n\n" % (k, '"%s"' % v if (" " in v or k == "ENV_SETUP") else v)
    return out.rstrip("\n") + "\n"


def write_conf(val, lang):
    """Writes config/moloch360.conf, keeping the present one as .old."""
    if os.path.exists(CONF):
        shutil.copy2(CONF, CONF + ".old")
    with open(CONF, "w", encoding="utf-8") as f:
        f.write(conf_text(val, messages(lang), datetime.date.today().isoformat()))


def environment(val):
    """What ENV_SETUP of these values really gives: paths of compiler and MPI, compiler called by mpif90.
    The commands run in a bash that loads script/m360_env.sh with a temporary configuration."""
    import tempfile
    out = {"fc": "", "mpif90": "", "mpirun": "", "mpi_uses": "", "error": ""}
    fc = val.get("COMPILER") or "ifort"
    with tempfile.NamedTemporaryFile("w", suffix=".conf", delete=False, encoding="utf-8") as f:
        f.write(conf_text(val, {}, ""))
        tmp = f.name
    cmd = ("source '%s/script/m360_env.sh' > /dev/null 2>&1 || echo ERR=1; echo FC=$(command -v %s); echo MPIF90=$(command -v mpif90); "
           "echo MPIRUN=$(command -v mpirun); echo USES=$(mpif90 --version 2>&1 | sed '/^[[:space:]]*$/d' | head -n 1)" % (HOME, fc))
    try:
        res = subprocess.run(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60,
                             env=dict(os.environ, M360_CONF=tmp)).stdout.decode("utf-8", "replace")
    except (OSError, subprocess.SubprocessError):
        res = "ERR=1"
    os.unlink(tmp)
    for line in res.splitlines():
        k, _, v = line.partition("=")
        if k == "ERR":
            out["error"] = "env"
        elif k == "FC":
            out["fc"] = v
        elif k == "MPIF90":
            out["mpif90"] = v
        elif k == "MPIRUN":
            out["mpirun"] = v
        elif k == "USES" and out["mpif90"]:
            out["mpi_uses"] = "gfortran" if "GNU" in v else "ifort" if ("ifort" in v or "Intel" in v) else ""
    return out


def check(val):
    """Checks of a set of values: {KEY: [level, code, detail]}, level ok / warn / bad; code is the key of
    a text of config/configure_messages.txt (empty when everything is fine)."""
    r = {}
    comp = val.get("COMPILER", "")
    env = environment(val) if comp in ("ifort", "gfortran") else {"fc": "", "mpif90": "", "mpi_uses": "", "error": ""}
    if comp not in ("ifort", "gfortran"):
        r["COMPILER"] = ["bad", "w_comp_bad", ""]
    elif not env["fc"]:
        r["COMPILER"] = ["bad", "w_comp_missing", comp]
    else:
        r["COMPILER"] = ["ok", "", env["fc"]]
    if '"' in val.get("ENV_SETUP", ""):
        r["ENV_SETUP"] = ["bad", "w_quote", ""]
    elif env["error"]:
        r["ENV_SETUP"] = ["bad", "k_env_fail", ""]
    elif not env["mpif90"]:
        r["ENV_SETUP"] = ["bad", "w_mpi_missing", ""]
    elif env["mpi_uses"] and env["mpi_uses"] != comp:
        r["ENV_SETUP"] = ["bad", "w_mpi_mismatch", env["mpi_uses"]]
    else:
        r["ENV_SETUP"] = ["ok", "", env["mpif90"]]
    e = val.get("ECCODES", "")
    if not e:
        r["ECCODES"] = ["bad", "w_empty", "ECCODES"]
    elif not ecc_ok(e):
        r["ECCODES"] = ["bad", "w_ecc_bad", e]
    elif ecc_compiler(e) and ecc_compiler(e) != comp:
        r["ECCODES"] = ["bad", "w_ecc_comp", ecc_compiler(e)]
    else:
        r["ECCODES"] = ["ok", "", ecc_ok(e)]
    s = val.get("STATIC_DATA", "")
    if not s:
        r["STATIC_DATA"] = ["bad", "w_empty", "STATIC_DATA"]
    elif not os.path.isdir(s):
        r["STATIC_DATA"] = ["bad", "w_nodir", s]
    elif not os.path.isfile(os.path.join(s, "orogr_global_latlon_1km.bin")):
        r["STATIC_DATA"] = ["warn", "w_nofile", "orogr_global_latlon_1km.bin"]
    else:
        r["STATIC_DATA"] = ["ok", "", ""]
    c = val.get("ECRAD_CLIM", "") or s
    miss = [f for f in ("ecrad_aerosol_cams_3d_climatology_47r1.txt", "ecrad_greenhouse_gas_climatology_46r1.txt")
            if not (c and os.path.isfile(os.path.join(c, f)))]
    if val.get("ECRAD_CLIM") and not os.path.isdir(val["ECRAD_CLIM"]):
        r["ECRAD_CLIM"] = ["bad", "w_nodir", val["ECRAD_CLIM"]]
    else:
        r["ECRAD_CLIM"] = ["bad", "w_nofile", miss[0]] if miss else ["ok", "", ""]
    i = val.get("INIT_DATA", "")
    if not i:
        r["INIT_DATA"] = ["bad", "w_empty", "INIT_DATA"]
    elif not os.path.isdir(i):
        r["INIT_DATA"] = ["warn", "w_nodir", i]
    elif not os.access(i, os.W_OK):
        r["INIT_DATA"] = ["bad", "k_nowrite", i]
    else:
        r["INIT_DATA"] = ["ok", "", ""]
    for k in ("DOMAIN_DIR", "RUN_DIR", "ZARR_WWW", "BUILD_DIR"):
        d = defaults(val)[k]
        up = d if os.path.isdir(d) else os.path.dirname(d)
        if " " in d or not d.startswith("/"):
            r[k] = ["bad", "w_abs", ""]
        elif not os.path.isdir(up) or not os.access(up, os.W_OK):
            r[k] = ["bad", "k_nowrite", d]
        else:
            r[k] = ["ok", "", d]
    return r


def main():
    # the texts are UTF-8 whatever the locale says (Python 3.6 falls back to ASCII with an unknown locale)
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace", line_buffering=True)
    sys.stdin = io.TextIOWrapper(sys.stdin.buffer, encoding="utf-8", errors="replace")
    args = sys.argv[1:]
    lang, auto, given = "", False, {}
    while args:
        a = args.pop(0)
        if a == "--lang" and args:
            lang = args.pop(0)
        elif a == "--yes":
            auto = True
        elif a == "--set" and args and "=" in args[0]:
            k, v = args.pop(0).split("=", 1)
            given[k] = v
        else:
            sys.exit(__doc__)
    if lang not in LANGS:
        lang = os.environ.get("LANG", "")[:2].lower()
        lang = lang if lang in LANGS else "en"
    T = messages(lang)
    for k in given:
        if k not in KEYS:
            sys.exit("unknown key: " + k)

    def say(key, *a):
        print(textwrap.fill(T[key] % a if a else T[key], 100))

    def ask(prompt, default):
        """Enter = default; '-' = empty."""
        if auto:
            return default
        try:
            ans = input("%s [%s]: " % (prompt, default)).strip()
        except EOFError:
            ans = ""
        return default if ans == "" else ("" if ans == "-" else ans)

    def ask_yes(key, *a, default=True):
        if auto:
            return default
        return ask(T[key] % a if a else T[key], T["yes"] if default else "n").lower() in YES

    def ask_path(prompt, default):
        while True:
            v = ask(prompt, default)
            if v == "" or auto:
                return v
            if " " in v:
                say("w_space")
            elif not v.startswith("/"):
                say("w_abs")
            else:
                return v.rstrip("/") or "/"

    old = read_conf(CONF)
    val = {k: given.get(k, old.get(k, "")) for k in KEYS}
    print()
    say("intro1", CONF)
    say("intro2")
    if old:
        say("existing", CONF + ".old")

    # 1. programs
    print("\n" + T["s_tools"])
    where = {}
    for tool in TOOLS:
        where[tool] = shutil.which(tool) or ""
        v = version(tool) if where[tool] else ""
        print("  %-11s %-50s %s" % (tool, where[tool] or T["notfound"], T["p_" + tool] + (" - " + v if v else "")))
    say("i_tools")

    # 2. compiler
    print("\n" + T["s_comp"])
    say("i_comp")
    prop = val["COMPILER"] or ("ifort" if where["ifort"] else "gfortran" if where["gfortran"] else "ifort")
    while True:
        val["COMPILER"] = ask(T["q_comp"], prop)
        if val["COMPILER"] in ("ifort", "gfortran"):
            break
        say("w_comp_bad")
        if auto:
            sys.exit(1)
    if not where[val["COMPILER"]]:
        say("w_comp_missing", val["COMPILER"])
    if not where["mpif90"]:
        say("w_mpi_missing")
    else:
        v = run(["mpif90", "--version"])
        uses = "gfortran" if "GNU" in v else "ifort" if ("ifort" in v or "Intel" in v) else ""
        if uses and uses != val["COMPILER"]:
            say("w_mpi_mismatch", v[:60])

    # 3. environment
    print("\n" + T["s_env"])
    say("i_env")
    mods = [m for m in os.environ.get("LOADEDMODULES", "").split(":") if m]
    if mods:
        say("i_env_mod", " ".join(mods))
    else:
        say("i_env_nomod")
    prop = val["ENV_SETUP"] or ("module load " + " ".join(mods) if mods else "")
    while True:
        val["ENV_SETUP"] = ask(T["q_env"], prop)
        if '"' not in val["ENV_SETUP"]:
            break
        say("w_quote")
        if auto:
            sys.exit(1)

    # 4. ecCodes
    print("\n" + T["s_ecc"])
    say("i_ecc")
    found = find_eccodes(val["ECCODES"])
    if found:
        say("i_ecc_found", found)
    else:
        say("i_ecc_none")
    val["ECCODES"] = ask_path(T["q_ecc"], val["ECCODES"] or found)
    lib = ecc_ok(val["ECCODES"])
    val["ECCODES_LIB"] = given.get("ECCODES_LIB", "")
    if not val["ECCODES"]:
        say("w_empty", "ECCODES")
    elif not lib:
        say("w_ecc_bad", val["ECCODES"])
    else:
        if lib.endswith("lib64") and not val["ECCODES_LIB"]:
            val["ECCODES_LIB"] = lib
            say("i_ecc_lib64")
        by = ecc_compiler(val["ECCODES"])
        if by and by != val["COMPILER"]:
            say("w_ecc_comp", by, val["COMPILER"])

    # 5. data: nothing is proposed, except what is already configured
    print("\n" + T["s_data"])
    say("i_static")
    val["STATIC_DATA"] = ask_path(T["q_static"], val["STATIC_DATA"])
    if not val["STATIC_DATA"]:
        say("w_empty", "STATIC_DATA")
    elif not os.path.isdir(val["STATIC_DATA"]):
        say("w_nodir", val["STATIC_DATA"])
    elif not os.path.isfile(os.path.join(val["STATIC_DATA"], "orogr_global_latlon_1km.bin")):
        say("w_nofile", "orogr_global_latlon_1km.bin", val["STATIC_DATA"])
    say("i_clim")
    val["ECRAD_CLIM"] = ask_path(T["q_clim"], val["ECRAD_CLIM"])
    d = val["ECRAD_CLIM"] or val["STATIC_DATA"]
    if d and os.path.isdir(d):
        for f in CLIM:
            if not os.path.isfile(os.path.join(d, f)):
                say("w_nofile", f, d)
    elif val["ECRAD_CLIM"]:
        say("w_nodir", val["ECRAD_CLIM"])
    say("i_init")
    val["INIT_DATA"] = ask_path(T["q_init"], val["INIT_DATA"])
    if not val["INIT_DATA"]:
        say("w_empty", "INIT_DATA")
    elif not os.path.isdir(val["INIT_DATA"]):
        say("w_nodir", val["INIT_DATA"])
        if ask_yes("q_mkdir", default=False):
            try:
                os.makedirs(val["INIT_DATA"])
            except OSError:
                say("w_mkdir")

    # 6. working directories
    print("\n" + T["s_dirs"])
    say("i_dirs")
    work = ["DOMAIN_DIR", "RUN_DIR", "ZARR_WWW", "BUILD_DIR"]
    if not ask_yes("q_dirs", default=not any(val[k] for k in work)):
        for k in work:
            val[k] = ask_path("%s (%s)" % (k, T["i_inside"]), val[k])

    # 7. summary and writing
    print("\n" + T["s_sum"])
    for k in KEYS:
        if k != "ECCODES_LIB" or val[k]:
            print("  %-12s %s" % (k, val[k]))
    if not ask_yes("q_write", CONF):
        say("aborted")
        sys.exit(1)

    write_conf(val, lang)
    say("written", CONF)
    print("\n" + T["next"])
    print("  make ecrad\n  make tools")
    say("next_doc", "doc/INSTALLATION%s.md" % ("" if lang == "en" else "_" + lang))


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print()
        sys.exit(130)
