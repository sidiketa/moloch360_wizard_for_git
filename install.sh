#!/bin/bash
# moloch360 - guided installation: from the package as downloaded to the executables and a test domain.
#
# usage:  ./install.sh [--lang en|fr|it] [--yes] [--no-domain]
#
# Steps, each one skipped when it is already done:
#   1. configuration   configure.sh, if config/moloch360.conf is not there yet
#   2. ecRad           make ecrad
#   3. programs        make tools   (premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram)
#   4. test domain     script/make_domain.sh, which also builds the model for that grid: the proposed domain
#                      (4 km over the Sahel) can be created as it is, changed, or skipped
# It can be run again after an error: what is already built is not built again.
#
#   --lang       language of the questions (default: from the LANG variable, else English)
#   --yes        no questions: found or configured values, and the proposed test domain
#   --no-domain  stop after the programs
#
# install.py does the same with Python 3. The texts are in config/configure_messages.txt.
# Needs bash 4 or later.
HOME_M360=$(cd "$(dirname "$0")" && pwd)
CONF=$HOME_M360/config/moloch360.conf
TOOLS="premoloch postmoloch convert_shf_to_grib2 read_grib2_write_metrogram raw2grib2 grib2raw"
DKEYS="clon clat dlat nlon nlat nlev nodes cpn tasks partition"
usage() { sed -n 2,19p "$0" | sed 's/^# \{0,1\}//'; exit 2; }
[ "${BASH_VERSINFO[0]}" -ge 4 ] || { echo "install.sh needs bash 4 or later: use python3 install.py"; exit 1; }

LANG_Q=""; AUTO=0; NODOMAIN=0
declare -A T D
while [ $# -gt 0 ]; do
  case $1 in
    --lang) [ $# -ge 2 ] || usage; LANG_Q=$2; shift 2;;
    --yes) AUTO=1; shift;;
    --no-domain) NODOMAIN=1; shift;;
    *) usage;;
  esac
done
case $LANG_Q in en|fr|it) ;; *) LANG_Q=${LANG:0:2}; LANG_Q=${LANG_Q,,}; case $LANG_Q in en|fr|it) ;; *) LANG_Q=en;; esac;; esac
while IFS='|' read -r key en fr it; do
  case $key in ""|\#*) continue;; esac
  case $LANG_Q in en) T[$key]=$en;; fr) T[$key]=$fr;; it) T[$key]=$it;; esac
done < "$HOME_M360/config/configure_messages.txt"

say() {              # say KEY [values]: text of KEY, folded at 100 columns
  local k=$1; shift
  # shellcheck disable=SC2059
  printf "${T[$k]}\n" "$@" | fold -s -w 100 | sed 's/[[:space:]]*$//'
}
ask() {              # ask PROMPT DEFAULT: answer in REPLY_V; Enter = default, "-" = empty
  local ans=""
  if [ $AUTO = 1 ]; then REPLY_V=$2; return; fi
  read -r -p "$1 [$2]: " ans || ans=""
  ans=$(echo "$ans" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//')
  if [ -z "$ans" ]; then REPLY_V=$2; elif [ "$ans" = "-" ]; then REPLY_V=""; else REPLY_V=$ans; fi
}
ask_yes() {          # ask_yes DEFAULT(y/n) KEY: true if the answer is yes
  local def=$1
  [ $AUTO = 1 ] && { [ "$def" = y ]; return; }
  [ "$def" = y ] && def=${T[yes]}
  ask "${T[$2]}" "$def"
  case ${REPLY_V,,} in y|yes|o|oui|s|si|sì) return 0;; *) return 1;; esac
}
configure() {
  if [ $AUTO = 1 ]; then "$HOME_M360/configure.sh" --lang $LANG_Q --yes; else "$HOME_M360/configure.sh" --lang $LANG_Q; fi
}
run_make() {         # run_make TARGET LOG: make with the output in LOG; stops everything on error
  local t0 rc
  mkdir -p "$(dirname "$2")"
  say b_running "make $1" "$2"
  t0=$(date +%s)
  make -C "$HOME_M360" "$1" > "$2" 2>&1; rc=$?
  if [ $rc -ne 0 ]; then
    say b_failed "$2"
    tail -n 15 "$2" | sed 's/^/  /'
    say b_hint
    exit 1
  fi
  say b_done $(( $(date +%s) - t0 ))
}
conf_value() {       # conf_value KEY: value of KEY in the configuration, without quotes
  sed -n "s/^$1=//p" "$CONF" | tail -n 1 | sed 's/^[[:space:]]*//; s/[[:space:]]*$//; s/^"//; s/"$//'
}

echo
say b_intro

# 1. configuration
echo; echo "${T[b_s_conf]}"
if [ ! -f "$CONF" ]; then
  say b_conf_none
  configure
else
  say b_conf_ok "$CONF"
  if ask_yes n q_reconf; then configure; fi
fi
[ -f "$CONF" ] || { say b_conf_fail; exit 1; }
BUILD=$(conf_value BUILD_DIR); BUILD=${BUILD:-$HOME_M360/build}
DOMDIR=$(conf_value DOMAIN_DIR); DOMDIR=${DOMDIR:-$HOME_M360/domain}
COMPILER=$(conf_value COMPILER); COMPILER=${COMPILER:-ifort}
ECRAD=$(sed -n 's/^ECRAD_BUILD[[:space:]]*=[[:space:]]*\([^[:space:]]*\).*/\1/p' "$HOME_M360/config/make.inc.$COMPILER" | head -n 1)
ECRAD=${ECRAD:-ecrad_$COMPILER}

# 2. ecRad
echo; echo "${T[b_s_ecrad]}"
if [ -f "$BUILD/ecrad/$ECRAD/lib/libradiation.a" ]; then
  say b_already "$BUILD/ecrad/$ECRAD/lib"
else
  run_make ecrad "$BUILD/install_ecrad.log"
fi

# 3. programs
echo; echo "${T[b_s_tools]}"
ALL=1; for t in $TOOLS; do [ -f "$BUILD/bin/$t" ] || ALL=0; done
if [ $ALL = 1 ]; then
  say b_already "$BUILD/bin"
else
  run_make tools "$BUILD/install_tools.log"
fi

# 4. test domain
MADE=""
if [ $NODOMAIN = 0 ]; then
  echo; echo "${T[b_s_dom]}"
  say b_dom_i
  D[name]=sahel_4km; D[clon]=4.9; D[clat]=16.1; D[dlat]=0.036; D[nlon]=646; D[nlat]=458; D[nlev]=60
  D[nodes]=6; D[cpn]=28; D[tasks]=168; D[partition]=""
  PARTS=""; PICK=""
  if command -v sinfo > /dev/null 2>&1; then
    while read -r p n c; do
      [[ $n =~ ^([0-9]+) ]] || continue; n=${BASH_REMATCH[1]}
      [[ $c =~ ^([0-9]+) ]] || continue; c=${BASH_REMATCH[1]}
      PARTS="$PARTS${PARTS:+,  }${p%\*} $n x $c"
      # the default partition (marked with *), else the first one
      if [[ $p == *\* ]] || [ -z "$PICK" ]; then
        [[ $PICK == *\** ]] || PICK="$p $n $c"
      fi
    done < <(sinfo -h -o "%P %D %c" 2>/dev/null)
  fi
  if [ -n "$PARTS" ]; then
    say b_dom_slurm "$PARTS"
    read -r p n c <<< "$PICK"
    D[partition]=${p%\*}; D[nodes]=$(( n < 6 ? n : 6 )); D[cpn]=$c; D[tasks]=$(( D[nodes] * D[cpn] ))
  else
    say b_dom_noslurm
  fi
  if ! command -v "${JS_SHELL:-js}" > /dev/null 2>&1; then
    say b_dom_nojs
  else
    while true; do
      say b_dom_vals
      printf "  %-10s %s\n" name "${D[name]}"
      for k in $DKEYS; do printf "  %-10s %-10s %s\n" "$k" "${D[$k]}" "${T[d_$k]}"; done
      if [ $AUTO = 1 ]; then CHOICE=1; else ask "${T[q_dom]}" 1; CHOICE=$REPLY_V; fi
      if [ "$CHOICE" = 2 ]; then
        while true; do
          ask "${T[d_name]}" "${D[name]}"; D[name]=$REPLY_V
          [[ ${D[name]} =~ ^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$ ]] && break
          say w_name
        done
        for k in $DKEYS; do
          [ $k = tasks ] && D[tasks]=$(( D[nodes] * D[cpn] ))        # proposal: all the cores
          while true; do
            ask "$k - ${T[d_$k]}" "${D[$k]}"; v=$REPLY_V
            case $k in
              partition) [[ $v =~ ^[A-Za-z0-9_.-]*$ ]] && OK=1 || OK=0;;
              clon|clat|dlat) [[ $v =~ ^-?[0-9]+(\.[0-9]+)?$ ]] && OK=1 || OK=0;;
              *) [[ $v =~ ^[1-9][0-9]*$ ]] && OK=1 || OK=0;;
            esac
            if [ $OK = 1 ]; then D[$k]=$v; break; fi
            say w_num
          done
        done
        continue
      fi
      break
    done
    if [ "$CHOICE" = 1 ]; then
      say b_dom_adj
      say b_dom_run
      ARGS=()
      for k in $DKEYS; do [ -n "${D[$k]}" ] && ARGS+=("$k=${D[$k]}"); done
      echo "  script/make_domain.sh ${D[name]} ${ARGS[*]}"
      if ! bash "$HOME_M360/script/make_domain.sh" "${D[name]}" "${ARGS[@]}"; then
        say b_dom_fail "$DOMDIR/${D[name]}/log/build.log"
        exit 1
      fi
      MADE=$DOMDIR/${D[name]}
    else
      say b_dom_skip
    fi
  fi
fi

echo
say b_end
say b_end_bin "$BUILD/bin"
if [ -n "$MADE" ]; then
  say b_end_dom "$MADE"
  say b_end_run
  echo "  $MADE/scripts/main.sh YYYYMMDDHH 6"
fi
if [ $LANG_Q = en ]; then say next_doc doc/INSTALLATION.md; else say next_doc "doc/INSTALLATION_$LANG_Q.md"; fi
