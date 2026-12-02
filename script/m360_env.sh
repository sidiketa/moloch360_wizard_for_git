# Ambiente comune di moloch360: da caricare con "source", lo fanno tutti gli script.
#   source /percorso/di/moloch360/script/m360_env.sh
# Legge config/moloch360.conf del pacchetto (oppure il file indicato da M360_CONF), mette i valori
# predefiniti alle cartelle lasciate vuote, esegue ENV_SETUP e aggiunge al PATH i comandi di ecCodes.
M360_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
M360_CONF=${M360_CONF:-$M360_HOME/config/moloch360.conf}
if [ ! -f "$M360_CONF" ]; then
  echo "moloch360: manca $M360_CONF (eseguire prima ./configure.sh oppure python3 configure.py, nella cartella del pacchetto)" >&2
  return 1 2>/dev/null || exit 1
fi
source "$M360_CONF"
COMPILER=${COMPILER:-ifort}
DOMAIN_DIR=${DOMAIN_DIR:-$M360_HOME/domain}
RUN_DIR=${RUN_DIR:-$M360_HOME/run}
ZARR_WWW=${ZARR_WWW:-$M360_HOME/zarr_viewer/www}
BUILD_DIR=${BUILD_DIR:-$M360_HOME/build}
ECRAD_CLIM=${ECRAD_CLIM:-$STATIC_DATA}
ECRAD_PARAM=$M360_HOME/src/ecrad_1p6p1_isac/ecrad_parameters_data
if [ -n "$ENV_SETUP" ]; then
  if ! type module > /dev/null 2>&1 && [ -f /etc/profile.d/modules.sh ]; then source /etc/profile.d/modules.sh; fi
  eval "$ENV_SETUP" || { echo "moloch360: ENV_SETUP fallito: $ENV_SETUP" >&2; return 1 2>/dev/null || exit 1; }
fi
case ":$PATH:" in *":$ECCODES/bin:"*) ;; *) PATH=$ECCODES/bin:$PATH;; esac
export M360_HOME M360_CONF COMPILER ECCODES STATIC_DATA ECRAD_CLIM ECRAD_PARAM INIT_DATA DOMAIN_DIR RUN_DIR ZARR_WWW BUILD_DIR PATH
