# moloch360 - compilazione di ecRad (versione ISAC) e di MOLOCH (CNR-ISAC, versione 26.2)
#
#   make ecrad                    compila ecRad in BUILD_DIR/ecrad (una volta sola)
#   make tools                    premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
#                                 (non dipendono dalla griglia: si compilano una volta sola)
#   make model INP=moloch360.inp  modello per la griglia e i processi MPI scritti in INP
#   make dimensions INP=...       mostra il dimensions.inc che verrebbe generato
#   make clean                    cancella oggetti ed eseguibili di MOLOCH in BUILD_DIR (non ecRad)
#
# Tutto il compilato va in BUILD_DIR (predefinita: build/); gli eseguibili in BUILD_DIR/bin.
# Percorsi e compilatore vengono da config/moloch360.conf, scritto da ./configure.sh (o configure.py); le opzioni del
# compilatore da config/make.inc.COMPILER. L'ambiente del compilatore (ENV_SETUP) lo carica make stesso.
# Il dominio (file di input, eseguibili copiati in DOMAIN_DIR/NOME/bin, script) lo crea
# script/make_domain.sh, che chiama "make tools" e "make model".

M360 := $(CURDIR)
CONF ?= $(M360)/config/moloch360.conf
ifeq ($(wildcard $(CONF)),)
  $(error $(CONF) non trovato: eseguire prima ./configure.sh (oppure python3 configure.py))
endif
include $(CONF)
COMPILER := $(or $(strip $(COMPILER)),ifort)
# Ogni comando di make gira in bash e carica prima l'ambiente (ENV_SETUP della configurazione, PATH di
# ecCodes) da script/m360_env.sh: non serve averlo caricato a mano nella shell da cui si lancia make.
SHELL := /bin/bash
export BASH_ENV := $(M360)/script/m360_env.sh
export M360_CONF := $(CONF)
include $(M360)/config/make.inc.$(COMPILER)

INP ?= config/moloch360.inp
B   := $(or $(strip $(BUILD_DIR)),$(M360)/build)
BIN := $(B)/bin
SM  := $(M360)/src/moloch
SC  := $(M360)/src/common
SR  := $(M360)/src/ecrad_1p6p1_isac
ECCODES_LIB ?= $(ECCODES)/lib
ECRAD := $(B)/ecrad/$(ECRAD_BUILD)
INC_ECC := -I$(ECCODES)/include
# libaec: serve solo se ecCodes e' stato compilato con ENABLE_AEC (dati CCSDS, come gli "open data" ECMWF)
LIBS_AEC := $(shell grep -qs "HAVE_AEC[ =]*1" $(ECCODES)/include/eccodes_config.h $(ECCODES)/lib/pkgconfig/eccodes.pc 2>/dev/null && echo -laec)
# -lz: zlib, per i blocchi Zarr scritti da postmoloch (src/common/write_zarr_part.F90)
LIB_ECC := -L$(ECCODES_LIB) -leccodes_f90 -leccodes $(LDLIBS_EXTRA) -lz $(LIBS_AEC)
LIB_RAD := $(ECRAD)/lib/libifs.a $(ECRAD)/lib/libradiation.a $(ECRAD)/lib/libifsrrtm.a \
           $(ECRAD)/lib/libifsaux.a $(ECRAD)/lib/libutilities.a $(ECRAD)/lib/libdrhook.a
GEN := $(M360)/script/gen_dimensions.sh
TAG := $(shell bash $(GEN) --tag $(INP) 2>/dev/null)

.PHONY: tools model dimensions ecrad clean

tools: $(BIN)/premoloch $(BIN)/postmoloch $(BIN)/convert_shf_to_grib2 $(BIN)/read_grib2_write_metrogram $(BIN)/raw2grib2 $(BIN)/grib2raw

# L'ordine dei file conta: prima quelli che definiscono i moduli usati dagli altri.

$(BIN)/premoloch: $(SC)/common_routines.F90 $(SC)/def_soil.F90 $(SC)/read_grib2_data.F90 $(SM)/premoloch.F90
	mkdir -p $(BIN) $(B)/premoloch
	cd $(B)/premoloch && $(FC) $(FCFLAGS) $(FCFLAGS_PRE) $(INC_ECC) -c $^
	cd $(B)/premoloch && $(FC) $(FCFLAGS) -o $@ *.o $(LIB_ECC)

$(BIN)/postmoloch: $(SC)/write_zarr_part.F90 $(SC)/write_grib2_data.F90 $(SC)/prepar_grib2_coding_data.F90 $(SC)/common_routines.F90 $(SM)/postmoloch.F90
	mkdir -p $(BIN) $(B)/postmoloch
	cd $(B)/postmoloch && $(FC) $(FCFLAGS) $(INC_ECC) -c $^
	cd $(B)/postmoloch && $(FC) $(FCFLAGS) -o $@ *.o $(LIB_ECC)

$(BIN)/convert_shf_to_grib2: $(SC)/write_zarr_part.F90 $(SC)/write_grib2_data.F90 $(SC)/convert_shf_to_grib2.F90
	mkdir -p $(BIN) $(B)/convert_shf_to_grib2
	cd $(B)/convert_shf_to_grib2 && $(FC) $(FCFLAGS) $(INC_ECC) -c $^
	cd $(B)/convert_shf_to_grib2 && $(FC) $(FCFLAGS) -o $@ *.o $(LIB_ECC)

$(BIN)/read_grib2_write_metrogram: $(SC)/common_routines.F90 $(SC)/read_grib2_data.F90 $(SC)/read_grib2_write_metrogram.F90
	mkdir -p $(BIN) $(B)/meteogram
	cd $(B)/meteogram && $(FC) $(FCFLAGS) $(INC_ECC) -c $^
	cd $(B)/meteogram && $(FC) $(FCFLAGS) -o $@ *.o $(LIB_ECC)

# Adattamento dei dati di ingresso di altri centri (script/get_data.py: ERA5, IFS open data):
# grib2raw decodifica e ritaglia, raw2grib2 riscrive in GRIB2 come premoloch si aspetta i dati ECMWF.
$(BIN)/raw2grib2: $(SC)/raw2grib2.F90
	mkdir -p $(BIN) $(B)/datatools
	cd $(B)/datatools && $(FC) $(FCFLAGS) $(INC_ECC) -o $@ $^ $(LIB_ECC)

$(BIN)/grib2raw: $(SC)/grib2raw.F90
	mkdir -p $(BIN) $(B)/datatools
	cd $(B)/datatools && $(FC) $(FCFLAGS) $(INC_ECC) -o $@ $^ $(LIB_ECC)

# Modello: griglia e processi MPI sono costanti di compilazione (dimensions.inc), generate da INP.
# Ogni combinazione ha la sua cartella BUILD_DIR/model_SIGLA e il suo eseguibile BUILD_DIR/bin/moloch_SIGLA.

MODEL_SRC := $(SC)/pochva_module.F90 $(SC)/pochva.F90 $(SM)/convection_tiedtke_module_mol.F90 \
             $(SM)/moloch_module.F90 $(SM)/radintecrad_mol.F90 $(SM)/moloch.F90

dimensions:
	@bash $(GEN) $(INP)

model:
	@bash $(GEN) --tag $(INP) > /dev/null
	@test -f $(ECRAD)/lib/libradiation.a || { echo "ecRad non compilato in $(ECRAD): eseguire prima  make ecrad"; exit 1; }
	mkdir -p $(BIN) $(B)/model_$(TAG)
	bash $(GEN) $(INP) > $(B)/model_$(TAG)/dimensions.inc
	cd $(B)/model_$(TAG) && $(FC_MPI) $(FCFLAGS_MPI) -Drad_ecmwf -I. -I$(ECRAD)/mod -I$(ECRAD)/include -c $(MODEL_SRC)
	cd $(B)/model_$(TAG) && $(FC_MPI) $(FCFLAGS_MPI) -o $(BIN)/moloch_$(TAG) *.o $(LIB_RAD)
	@echo "compilato $(BIN)/moloch_$(TAG)"

# ecRad: i sorgenti restano intatti in src/ecrad_1p6p1_isac; qui se ne fa una copia in BUILD_DIR/ecrad
# e la si compila con gli script della distribuzione ISAC, nella cartella del compilatore scelto.
# Risultato: BUILD_DIR/ecrad/ECRAD_BUILD/lib, mod, include.

ecrad:
	mkdir -p $(B)/ecrad
	cp -r $(SR)/ecrad_sources $(SR)/$(ECRAD_BUILD) $(B)/ecrad/
	cd $(ECRAD) && bash ./sources_copy.script && bash ./compil.script
	@test -f $(ECRAD)/lib/libradiation.a && echo "ecRad compilato in $(ECRAD)"

clean:
	rm -rf $(B)/bin $(B)/premoloch $(B)/postmoloch $(B)/convert_shf_to_grib2 $(B)/meteogram $(B)/model_*
