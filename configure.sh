#!/bin/bash
# moloch360 - guided configuration: the first step after getting the package.
#
# usage:  ./configure.sh [--lang en|fr|it] [--yes] [--set KEY=VALUE ...]
#
# It looks for the compilers, MPI, ecCodes and the other programs on this system, proposes what it finds,
# asks the rest (data directories are left to you), and writes config/moloch360.conf, the file read by the
# Makefile and by all the scripts. It can be run again at any time: the present values are proposed and the
# old file is kept as config/moloch360.conf.old.
#
#   --lang     language of the questions (default: from the LANG variable, else English)
#   --yes      no questions: accept what is found or already configured (for automatic installations)
#   --set      give a value from the command line, e.g. --set STATIC_DATA=/data/geo (it becomes the proposal)
#
# configure.py does the same with Python 3. The texts are in config/configure_messages.txt.
# Needs bash 4 or later.
HOME_M360=$(cd "$(dirname "$0")" && pwd)
CONF=$HOME_M360/config/moloch360.conf
KEYS="COMPILER ENV_SETUP ECCODES ECCODES_LIB STATIC_DATA ECRAD_CLIM INIT_DATA DOMAIN_DIR RUN_DIR ZARR_WWW BUILD_DIR"
TOOLS="make ifort gfortran mpif90 mpirun codes_info sbatch js wgrib2 curl python3"
CLIM="ecrad_aerosol_cams_3d_climatology_47r1.txt ecrad_greenhouse_gas_climatology_46r1.txt"
usage() { sed -n 2,16p "$0" | sed 's/^# \{0,1\}//'; exit 2; }
[ "${BASH_VERSINFO[0]}" -ge 4 ] || { echo "configure.sh needs bash 4 or later: use python3 configure.py"; exit 1; }

LANG_Q=""; AUTO=0
declare -A GIVEN VAL OLD T WHERE
while [ $# -gt 0 ]; do
  case $1 in
    --lang) [ $# -ge 2 ] || usage; LANG_Q=$2; shift 2;;
    --yes) AUTO=1; shift;;
    --set) [[ $2 == *=* ]] || usage; GIVEN[${2%%=*}]=${2#*=}; shift 2;;
    *) usage;;
  esac
done
case $LANG_Q in en|fr|it) ;; *) LANG_Q=${LANG:0:2}; LANG_Q=${LANG_Q,,}; case $LANG_Q in en|fr|it) ;; *) LANG_Q=en;; esac;; esac
for k in "${!GIVEN[@]}"; do [[ " $KEYS " == *" $k "* ]] || { echo "unknown key: $k"; exit 2; }; done

# texts: key|English|Français|Italiano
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
ask_yes() {          # ask_yes DEFAULT(y/n) KEY [values]: true if the answer is yes
  local def=$1 k=$2; shift 2
  [ $AUTO = 1 ] && { [ "$def" = y ]; return; }
  # shellcheck disable=SC2059
  [ "$def" = y ] && def=${T[yes]}
  ask "$(printf "${T[$k]}" "$@")" "$def"
  case ${REPLY_V,,} in y|yes|o|oui|s|si|sì) return 0;; *) return 1;; esac
}
ask_path() {         # ask_path PROMPT DEFAULT: absolute path without spaces, or empty
  while true; do
    ask "$1" "$2"
    [ -z "$REPLY_V" ] || [ $AUTO = 1 ] && return
    if [[ $REPLY_V == *" "* ]]; then say w_space
    elif [[ $REPLY_V != /* ]]; then say w_abs
    else [ "$REPLY_V" != / ] && REPLY_V=${REPLY_V%/}; return; fi
  done
}
first_line() { "$@" 2>&1 | sed '/^[[:space:]]*$/d' | head -n 1 | sed 's/^[[:space:]]*//; s/[[:space:]]*$//'; }
version() {
  case $1 in
    js|wgrib2) ;;
    codes_info) first_line codes_info -v | cut -c1-70;;
    *) first_line "$1" --version | cut -c1-70;;
  esac
}
ecc_ok() {           # ecc_ok DIR: prints the library directory of an ecCodes with the Fortran interface
  local d=$1 lib
  [ -n "$d" ] && [ -f "$d/include/eccodes.mod" ] || return 1
  for lib in lib lib64; do
    if ls "$d/$lib"/libeccodes_f90.* > /dev/null 2>&1; then echo "$d/$lib"; return 0; fi
  done
  return 1
}
ecc_compiler() {     # compiler that wrote eccodes.mod: gfortran module files are gzip files, the Intel ones are not
  [ -f "$1/include/eccodes.mod" ] || return
  if [ "$(head -c 2 "$1/include/eccodes.mod" | od -An -tx1 | tr -d ' \n')" = 1f8b ]; then echo gfortran; else echo ifort; fi
}
find_eccodes() {     # find_eccodes FIRST: first directory that holds a usable ecCodes
  local d p tool
  local cand=("$1" "$ECCODES_DIR" "$ECCODES" "$ECCODES_ROOT")
  for tool in codes_info grib_ls; do
    p=$(command -v $tool 2>/dev/null) && cand+=("$(dirname "$(dirname "$(readlink -f "$p")")")")
  done
  for d in /opt/eccodes* /usr/local/eccodes* /usr/local /usr; do [ -d "$d" ] && cand+=("$d"); done
  for d in "${cand[@]}"; do
    if ecc_ok "$d" > /dev/null; then echo "$d"; return 0; fi
  done
  return 1
}

# present configuration, if any
if [ -f "$CONF" ]; then
  while IFS= read -r line; do
    if [[ $line =~ ^([A-Z_0-9]+)=(.*)$ ]]; then
      v=${BASH_REMATCH[2]}; v=$(echo "$v" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//; s/^"//; s/"$//')
      OLD[${BASH_REMATCH[1]}]=$v
    fi
  done < "$CONF"
fi
for k in $KEYS; do
  if [ -n "${GIVEN[$k]+x}" ]; then VAL[$k]=${GIVEN[$k]}; else VAL[$k]=${OLD[$k]}; fi
done
echo
say intro1 "$CONF"
say intro2
[ ${#OLD[@]} -gt 0 ] && say existing "$CONF.old"

# 1. programs
echo; echo "${T[s_tools]}"
for tool in $TOOLS; do
  WHERE[$tool]=$(command -v $tool 2>/dev/null)
  v=""; [ -n "${WHERE[$tool]}" ] && v=$(version $tool)
  printf "  %-11s %-50s %s\n" "$tool" "${WHERE[$tool]:-${T[notfound]}}" "${T[p_$tool]}${v:+ - $v}"
done
say i_tools

# 2. compiler
echo; echo "${T[s_comp]}"
say i_comp
PROP=${VAL[COMPILER]}
[ -z "$PROP" ] && { if [ -n "${WHERE[ifort]}" ]; then PROP=ifort; elif [ -n "${WHERE[gfortran]}" ]; then PROP=gfortran; else PROP=ifort; fi; }
while true; do
  ask "${T[q_comp]}" "$PROP"; VAL[COMPILER]=$REPLY_V
  case ${VAL[COMPILER]} in ifort|gfortran) break;; esac
  say w_comp_bad
  [ $AUTO = 1 ] && exit 1
done
[ -z "${WHERE[${VAL[COMPILER]}]}" ] && say w_comp_missing "${VAL[COMPILER]}"
if [ -z "${WHERE[mpif90]}" ]; then
  say w_mpi_missing
else
  v=$(first_line mpif90 --version); USES=""
  case $v in *GNU*) USES=gfortran;; *ifort*|*Intel*) USES=ifort;; esac
  [ -n "$USES" ] && [ "$USES" != "${VAL[COMPILER]}" ] && say w_mpi_mismatch "${v:0:60}"
fi

# 3. environment
echo; echo "${T[s_env]}"
say i_env
MODS=$(echo "$LOADEDMODULES" | tr ':' ' ' | sed 's/  */ /g; s/^ //; s/ $//')
if [ -n "$MODS" ]; then say i_env_mod "$MODS"; else say i_env_nomod; fi
PROP=${VAL[ENV_SETUP]}; [ -z "$PROP" ] && [ -n "$MODS" ] && PROP="module load $MODS"
while true; do
  ask "${T[q_env]}" "$PROP"; VAL[ENV_SETUP]=$REPLY_V
  [[ ${VAL[ENV_SETUP]} != *'"'* ]] && break
  say w_quote
  [ $AUTO = 1 ] && exit 1
done

# 4. ecCodes
echo; echo "${T[s_ecc]}"
say i_ecc
FOUND=$(find_eccodes "${VAL[ECCODES]}")
if [ -n "$FOUND" ]; then say i_ecc_found "$FOUND"; else say i_ecc_none; fi
ask_path "${T[q_ecc]}" "${VAL[ECCODES]:-$FOUND}"; VAL[ECCODES]=$REPLY_V
LIB=$(ecc_ok "${VAL[ECCODES]}")
VAL[ECCODES_LIB]=${GIVEN[ECCODES_LIB]}
if [ -z "${VAL[ECCODES]}" ]; then
  say w_empty ECCODES
elif [ -z "$LIB" ]; then
  say w_ecc_bad "${VAL[ECCODES]}"
else
  if [[ $LIB == *lib64 ]] && [ -z "${VAL[ECCODES_LIB]}" ]; then VAL[ECCODES_LIB]=$LIB; say i_ecc_lib64; fi
  BY=$(ecc_compiler "${VAL[ECCODES]}")
  [ -n "$BY" ] && [ "$BY" != "${VAL[COMPILER]}" ] && say w_ecc_comp "$BY" "${VAL[COMPILER]}"
fi

# 5. data: nothing is proposed, except what is already configured
echo; echo "${T[s_data]}"
say i_static
ask_path "${T[q_static]}" "${VAL[STATIC_DATA]}"; VAL[STATIC_DATA]=$REPLY_V
if [ -z "${VAL[STATIC_DATA]}" ]; then say w_empty STATIC_DATA
elif [ ! -d "${VAL[STATIC_DATA]}" ]; then say w_nodir "${VAL[STATIC_DATA]}"
elif [ ! -f "${VAL[STATIC_DATA]}/orogr_global_latlon_1km.bin" ]; then say w_nofile orogr_global_latlon_1km.bin "${VAL[STATIC_DATA]}"
fi
say i_clim
ask_path "${T[q_clim]}" "${VAL[ECRAD_CLIM]}"; VAL[ECRAD_CLIM]=$REPLY_V
D=${VAL[ECRAD_CLIM]:-${VAL[STATIC_DATA]}}
if [ -n "$D" ] && [ -d "$D" ]; then
  for f in $CLIM; do [ -f "$D/$f" ] || say w_nofile "$f" "$D"; done
elif [ -n "${VAL[ECRAD_CLIM]}" ]; then
  say w_nodir "${VAL[ECRAD_CLIM]}"
fi
say i_init
ask_path "${T[q_init]}" "${VAL[INIT_DATA]}"; VAL[INIT_DATA]=$REPLY_V
if [ -z "${VAL[INIT_DATA]}" ]; then say w_empty INIT_DATA
elif [ ! -d "${VAL[INIT_DATA]}" ]; then
  say w_nodir "${VAL[INIT_DATA]}"
  if ask_yes n q_mkdir; then mkdir -p "${VAL[INIT_DATA]}" 2>/dev/null || say w_mkdir; fi
fi

# 6. working directories
echo; echo "${T[s_dirs]}"
say i_dirs
WORK="DOMAIN_DIR RUN_DIR ZARR_WWW BUILD_DIR"
DEF=y; for k in $WORK; do [ -n "${VAL[$k]}" ] && DEF=n; done
if ! ask_yes $DEF q_dirs; then
  for k in $WORK; do ask_path "$k (${T[i_inside]})" "${VAL[$k]}"; VAL[$k]=$REPLY_V; done
fi

# 7. summary and writing
echo; echo "${T[s_sum]}"
for k in $KEYS; do
  [ $k = ECCODES_LIB ] && [ -z "${VAL[$k]}" ] && continue
  printf "  %-12s %s\n" "$k" "${VAL[$k]}"
done
if ! ask_yes y q_write "$CONF"; then say aborted; exit 1; fi
comment() {          # comment KEY [values]: text of KEY as comment lines
  local k=$1; shift
  # shellcheck disable=SC2059
  printf "# ${T[$k]}\n" "$@"
}
[ -f "$CONF" ] && cp -p "$CONF" "$CONF.old"
{
  comment c_head1 "$(date +%Y-%m-%d)"; comment c_head2; comment c_head3; comment c_head4; echo
  for k in $KEYS; do
    [ $k = ECCODES_LIB ] && [ -z "${VAL[$k]}" ] && continue
    [ $k = DOMAIN_DIR ] && { comment c_dirs; echo; }
    comment c_$k
    v=${VAL[$k]}
    if [[ $v == *" "* ]] || [ $k = ENV_SETUP ]; then echo "$k=\"$v\""; else echo "$k=$v"; fi
    [ $k = BUILD_DIR ] || echo
  done
} > "$CONF.new" && mv "$CONF.new" "$CONF" || { echo "cannot write $CONF"; exit 1; }
say written "$CONF"
echo; echo "${T[next]}"
printf "  make ecrad\n  make tools\n"
if [ $LANG_Q = en ]; then say next_doc doc/INSTALLATION.md; else say next_doc "doc/INSTALLATION_$LANG_Q.md"; fi
