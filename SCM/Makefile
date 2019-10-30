#
# Makefile for PAM library
# Author: Andrei Ryjkov, ARQI
# History:
# 	Oct 15, 2018 - created
#	Oct 24, 2019 - migrated to ppp2
#	Oct 29, 2019 - adapted for SCM code (Sarah Hanna)

SHELL = /bin/bash

#FC = ifort
FC = gfortran
# DEBUG = DEBUG

NETCDFINC_gfortran = -I/HOME/opt/NETCDF-4.6.3/GCC/include
NETCDFLIB_gfortran = -L/HOME/opt/NETCDF-4.6.3/GCC/lib -fPIC -lnetcdff -lnetcdf -lhdf5_hl -lhdf5 -lz -lm
# NETCDFINC_ifort = -I/local/RAID/arqj/rya/usr/local/netcdf-4.6.1/include
# NETCDFLIB_ifort = -L/local/RAID/arqj/rya/usr/local/netcdf-4.6.1/lib -lnetcdff -lnetcdf
NETCDFINC_ifort = -I/fs/site1/dev/eccc/aq/r1/anr001/PAM/intel_netcdf
NETCDFLIB_ifort = -L/fs/site1/dev/eccc/aq/r1/anr001/PAM/intel_netcdf -lnetcdff -lnetcdf -Xlinker -rpath -Xlinker /fs/site1/dev/eccc/aq/r1/anr001/PAM/intel_netcdf


OPTS_ifort = -fpp -O2 -fp-model source -real-size 64 -double-size 64
# -real-size 128 -double-size 128
# -fp-model strict -mp1 fast=2 -real-size 64
OPTS_DEBUG_ifort = -fpp -O0 -debug -g -C -traceback -real-size 64 -check all -warn all
# -fpe0 -init=zero,snan,arrays
# -warn all -fp-model source -init=zero -init=array -fp-model precise -mp1

OPTS_gfortran = -O2 -ffree-form -fdefault-real-8 -fdefault-double-8 
# -fsignaling-nans -frounding-math -fdefault-real-8
OPTS_DEBUG_gfortran = -Og -g -fbacktrace -fcheck=all -ffree-form -finit-real=nan -fsignaling-nans -frounding-math
# -finit-local-zero -Wuninitialized

OPTS_pgf90 = -O2
OPTS_DEBUG_pgf90 = -O0 -g

FFLAGS_Linux_x86-64 = $(OPTS_$(FC))
FFLAGS_DEBUGLinux_x86-64 = $(OPTS_DEBUG_$(FC))

LIBNAME = $(PWD)/libpam_$(FC).a
SCMNAME = $(PWD)/scmpam_$(FC)

.SUFFIXES: $(SUFFIXES) .f90

.FMODULES = gen/sdtmp_mod.f90 gen/cnevdt_mod.f90 gen/fpdef_mod.f90 gen/mbnds_mod.f90 gen/sdparm_mod.f90 gen/sdcode_mod.f90 \
	    gen/sdphys_mod.f90 gen/sdpio_mod.f90 gen/sdtblf_mod.f90 \
	    cloud/cnparmb_mod.f90 cloud/cnparm_mod.f90 cloud/cnparmt_mod.f90 cloud/scparm_mod.f90 \
	    coag/coadat_mod.f90 dust/duparm1_mod.f90 emis/sdemi_mod.f90 \
	    iface/compar_mod.f90 iface/sdi_mod.f90 iface/sdinfo_mod.f90 rad/rdmod_mod.f90
#gen/pam_psizes.f90 

.FFILES = cloud/ccnact.f90 cloud/ccnc.f90 cloud/ccnpar.f90 cloud/cdncem.f90 cloud/cnbnds.f90 cloud/cncdnca.f90 cloud/cncdncb.f90 cloud/cnextr.f90 \
	  cloud/cnextrp.f90 cloud/cngrw.f90 cloud/cnigge.f90 cloud/cnigwm.f90 cloud/cnintp.f90  \
	  cloud/cnrat.f90 cloud/cnrcal.f90 cloud/cnsbnd.f90 cloud/cntscl.f90 cloud/colleff.f90 cloud/equip.f90 cloud/fillh.f90 cloud/scconf.f90 cloud/scldsp.f90 \
	  cloud/scmicp.f90 cloud/scmom.f90 cloud/scwatm.f90 cloud/sicprd.f90 cloud/suloxi.f90 cloud/swetdep.f90 \
	  coag/coag.f90 coag/coagm.f90 coag/coagn.f90 coag/sdmap.f90 \
	  depo/drydep.f90 depo/grvstl.f90 depo/gspar.f90 depo/vsrad.f90 diag/amdiag.f90 \
	  diag/cndiag.f90 diag/diagflx.f90 diag/diagsdw.f90 diag/extac.f90 diag/intsd.f90 diag/intsdpm.f90 diag/pamd.f90 diag/pamdi.f90 diag/sdfilt.f90 diag/vintsd.f90 \
	  dust/dplaout.f90 dust/dufcc.f90 dust/duinit1.f90 dust/dustem.f90 dust/dustp.f90 \
	  emis/priaem.f90 emis/sdpemi.f90 \
	  gen/agebc.f90 gen/avgtnd.f90 gen/avgtndd.f90 gen/avgtndg.f90 gen/cnconf.f90 gen/cornme.f90 gen/cornmi.f90 \
	  gen/nm2par.f90 gen/nm2pari.f90 gen/nm2parx.f90 gen/nm2pla.f90 gen/pam.f90 gen/pla2nm.f90 \
	  gen/sdaprop.f90 gen/sdconf.f90 gen/sddens.f90 \
	  gen/sdread.f90 gen/sdsum.f90 gen/wrn.f90 gen/xit.f90 gtpconv/bhnucl.f90 \
	  gtpconv/dunnepar.f90 gtpconv/dunucl.f90 gtpconv/grwtrm.f90 gtpconv/gtpcnv.f90 gtpconv/gtsoa.f90 gtpconv/gtss.f90 \
	  gtpconv/pgrpar.f90 gtpconv/pgrwth0.f90 gtpconv/pgrwthc.f90 gtpconv/pgrwthn.f90 gtpconv/pgrwths.f90 gtpconv/tbnucl.f90 \
	  iface/geninit.f90 iface/initphys.f90 iface/pamdiag.f90 iface/pamdriv.f90 iface/sdcopye.f90 iface/sdcopyi.f90 \
	  iface/sdinit.f90 iface/sdinp.f90 iface/trburd.f90 iface/trconc.f90 iface/trnum.f90 \
	  rad/aeromx3data.f90 rad/aeromx3op.f90 rad/dustaerop.f90 rad/effrv.f90 rad/effrve.f90 rad/mvidx.f90 rad/radpare.f90 \
	  rad/radpari.f90 rad/rdconf.f90 rad/ssaltaerop.f90 \
	  seas/ssfcc.f90 seas/ssgen.f90
#scm/pam_chem.f90 scm/pam_cloud.f90 scm/pam_vert.f90 scm/pam_ems_dep.f90 scm/pam_io.f90

.OFILES   = $(.FFILES:.f90=.o)

.OMODULES = $(.FMODULES:.f90=.o)

.OMODS    = $(.FMODULES:.f90=.mod)

.SCM_FFILES = lib/scm/pam_io.f90 scm_pam.f90
.SCM_OFILES = $(.SCM_FFILES:.f90=.o)

%.o: %.mod

.f90.o:
	@echo "$< =-> $@"
	$(FC) $(FFLAGS_$(DEBUG)$(BASE_ARCH)) $(INCLUDE) -c $< -o $@

.f90.mod:
	@echo "$< =-> $(<D)/$(@F:.mod=.o)"
	$(FC) $(FFLAGS_$(DEBUG)$(BASE_ARCH)) $(INCLUDE) -c $< -module $(@D) -o $(<D)/$(@F:.mod=.o)

all:
	@echo "Target all"
	$(MAKE) clean
	$(MAKE) fast
	$(MAKE) library
	#$(MAKE) scm

fast:
	@echo "Target fast"
	cd ../PAM; $(MAKE) -f ../SCM/Makefile  $(.OMODULES) INCLUDE=-I.
	cd ../PAM; $(MAKE) -f ../SCM/Makefile -j 16 $(.OFILES) INCLUDE="-I. $(NETCDFINC_$(FC))"

library:
	@echo "Target library"
	rm -f $(LIBNAME)
	cd ../PAM; ar r $(LIBNAME) $(.OMODULES) $(.OFILES);

scm:
	@echo "Target SCM"
	echo $(LIBNAME)
	$(MAKE) -j 16 $(.SCM_OFILES)   INCLUDE="-Ilib -I. $(NETCDFINC_$(FC))"
	$(FC)         $(.SCM_OFILES)   $(LIBNAME)         $(NETCDFLIB_$(FC))   -o $(SCMNAME)

clean:
	@echo "Target clean"
	rm -f $(SCMNAME) $(LIBNAME) ../PAM/*/*.o ../PAM/*.mod *.o *.mod ../PAM/*__genmod.f90 *__genmod.f90


