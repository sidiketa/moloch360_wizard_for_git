#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""moloch360 - guided installation: from the package as downloaded to the executables and a test domain.

usage:  python3 install.py [--lang en|fr|it] [--yes] [--no-domain]

Steps, each one skipped when it is already done:
  1. configuration   configure.py, if config/moloch360.conf is not there yet
  2. ecRad           make ecrad
  3. programs        make tools   (premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram)
  4. test domain     script/make_domain.sh, which also builds the model for that grid: the proposed domain
                     (4 km over the Sahel) can be created as it is, changed, or skipped
It can be run again after an error: what is already built is not built again.

  --lang       language of the questions (default: from the LANG variable, else English)
  --yes        no questions: found or configured values, and the proposed test domain
  --no-domain  stop after the programs

install.sh does the same with bash only. The texts are in config/configure_messages.txt.
"""
import io
import os
import re
import shutil
import subprocess
import sys
import textwrap
import time

sys.dont_write_bytecode = True        # no __pycache__ in the package
import configure as C  # noqa: E402

HOME = C.HOME
CONF = C.CONF
TOOLS = ["premoloch", "postmoloch", "convert_shf_to_grib2", "read_grib2_write_metrogram", "raw2grib2", "grib2raw"]
DKEYS = ["clon", "clat", "dlat", "nlon", "nlat", "nlev", "nodes", "cpn", "tasks", "partition"]
REAL = ("clon", "clat", "dlat")


def main():
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace", line_buffering=True)
    sys.stdin = io.TextIOWrapper(sys.stdin.buffer, encoding="utf-8", errors="replace")
    args, lang, auto, nodomain = sys.argv[1:], "", False, False
    while args:
        a = args.pop(0)
        if a == "--lang" and args:
            lang = args.pop(0)
        elif a == "--yes":
            auto = True
        elif a == "--no-domain":
            nodomain = True
        else:
            sys.exit(__doc__)
    if lang not in C.LANGS:
        lang = os.environ.get("LANG", "")[:2].lower()
        lang = lang if lang in C.LANGS else "en"
    T = C.messages(lang)

    def say(key, *a):
        print(textwrap.fill(T[key] % a if a else T[key], 100))

    def ask(prompt, default):
        if auto:
            return default
        try:
            ans = input("%s [%s]: " % (prompt, default)).strip()
        except EOFError:
            ans = ""
        return default if ans == "" else ("" if ans == "-" else ans)

    def ask_yes(key, default):
        if auto:
            return default
        return ask(T[key], T["yes"] if default else "n").lower() in C.YES

    def configure():
        subprocess.call([sys.executable, os.path.join(HOME, "configure.py"), "--lang", lang] + (["--yes"] if auto else []))

    def make(target, what, log):
        os.makedirs(os.path.dirname(log), exist_ok=True)
        say("b_running", what, log)
        t0 = time.time()
        with open(log, "w") as f:
            rc = subprocess.call(["make", "-C", HOME, target], stdout=f, stderr=subprocess.STDOUT)
        if rc != 0:
            say("b_failed", log)
            with open(log, encoding="utf-8", errors="replace") as f:
                print("".join("  " + x for x in f.readlines()[-15:]), end="")
            say("b_hint")
            sys.exit(1)
        say("b_done", "%d" % (time.time() - t0))

    print()
    say("b_intro")

    # 1. configuration
    print("\n" + T["b_s_conf"])
    if not os.path.isfile(CONF):
        say("b_conf_none")
        configure()
    else:
        say("b_conf_ok", CONF)
        if ask_yes("q_reconf", False):
            configure()
    if not os.path.isfile(CONF):
        say("b_conf_fail")
        sys.exit(1)
    conf = C.read_conf(CONF)
    build = conf.get("BUILD_DIR") or os.path.join(HOME, "build")
    domdir = conf.get("DOMAIN_DIR") or os.path.join(HOME, "domain")
    ecrad = "ecrad_" + (conf.get("COMPILER") or "ifort")
    with open(os.path.join(HOME, "config", "make.inc." + (conf.get("COMPILER") or "ifort"))) as f:
        m = re.search(r"^ECRAD_BUILD\s*=\s*(\S+)", f.read(), re.M)
        ecrad = m.group(1) if m else ecrad

    # 2. ecRad
    print("\n" + T["b_s_ecrad"])
    lib = os.path.join(build, "ecrad", ecrad, "lib", "libradiation.a")
    if os.path.isfile(lib):
        say("b_already", os.path.dirname(lib))
    else:
        make("ecrad", "make ecrad", os.path.join(build, "install_ecrad.log"))

    # 3. programs
    print("\n" + T["b_s_tools"])
    if all(os.path.isfile(os.path.join(build, "bin", t)) for t in TOOLS):
        say("b_already", os.path.join(build, "bin"))
    else:
        make("tools", "make tools", os.path.join(build, "install_tools.log"))

    # 4. test domain
    made = ""
    if not nodomain:
        print("\n" + T["b_s_dom"])
        say("b_dom_i")
        d = {"name": "sahel_4km", "clon": "4.9", "clat": "16.1", "dlat": "0.036", "nlon": "646", "nlat": "458", "nlev": "60",
             "nodes": "6", "cpn": "28", "tasks": "168", "partition": ""}
        parts = []
        if shutil.which("sinfo"):
            try:
                out = subprocess.run(["sinfo", "-h", "-o", "%P %D %c"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=20).stdout.decode("utf-8", "replace")
            except (OSError, subprocess.SubprocessError):
                out = ""
            for line in out.splitlines():
                p = line.split()
                if len(p) == 3 and re.match(r"^\d+", p[1]) and re.match(r"^\d+", p[2]):
                    parts.append((p[0], int(re.match(r"^\d+", p[1]).group()), int(re.match(r"^\d+", p[2]).group())))
        if parts:
            say("b_dom_slurm", ",  ".join("%s %d x %d" % (p[0].rstrip("*"), p[1], p[2]) for p in parts))
            pick = ([p for p in parts if p[0].endswith("*")] or parts)[0]      # the default partition, else the first
            d["partition"] = pick[0].rstrip("*")
            d["nodes"] = str(min(pick[1], 6))
            d["cpn"] = str(pick[2])
            d["tasks"] = str(int(d["nodes"]) * int(d["cpn"]))
        else:
            say("b_dom_noslurm")
        if not (shutil.which(os.environ.get("JS_SHELL", "js"))):
            say("b_dom_nojs")
        else:
            while True:
                say("b_dom_vals")
                print("  %-10s %s" % ("name", d["name"]))
                for k in DKEYS:
                    print("  %-10s %-10s %s" % (k, d[k], T["d_" + k]))
                choice = "1" if auto else ask(T["q_dom"], "1")
                if choice == "2":
                    while True:
                        d["name"] = ask(T["d_name"], d["name"])
                        if re.match(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$", d["name"]):
                            break
                        say("w_name")
                    for k in DKEYS:
                        if k == "tasks":
                            d[k] = str(int(d["nodes"]) * int(d["cpn"]))        # proposal: all the cores
                        while True:
                            v = ask("%s - %s" % (k, T["d_" + k]), d[k])
                            ok = (re.match(r"^[A-Za-z0-9_.-]*$", v) if k == "partition" else
                                  re.match(r"^-?\d+(\.\d+)?$", v) if k in REAL else re.match(r"^[1-9]\d*$", v))
                            if ok:
                                d[k] = v
                                break
                            say("w_num")
                    continue
                break
            if choice == "1":
                say("b_dom_adj")
                say("b_dom_run")
                cmd = ["bash", os.path.join(HOME, "script", "make_domain.sh"), d["name"]] + ["%s=%s" % (k, d[k]) for k in DKEYS if d[k]]
                print("  " + " ".join(["script/make_domain.sh"] + cmd[2:]))
                sys.stdout.flush()
                if subprocess.call(cmd) != 0:
                    say("b_dom_fail", os.path.join(domdir, d["name"], "log", "build.log"))
                    sys.exit(1)
                made = os.path.join(domdir, d["name"])
            else:
                say("b_dom_skip")

    print()
    say("b_end")
    say("b_end_bin", os.path.join(build, "bin"))
    if made:
        say("b_end_dom", made)
        say("b_end_run")
        print("  %s/scripts/main.sh YYYYMMDDHH 6" % made)
    say("next_doc", "doc/INSTALLATION%s.md" % ("" if lang == "en" else "_" + lang))


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print()
        sys.exit(130)
