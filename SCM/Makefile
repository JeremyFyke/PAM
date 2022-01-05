#
# Makefile for PAM library
# Author: Andrei Ryjkov, ARQI
# History:
# 	Oct 15, 2018 - created
#	Oct 24, 2019 - migrated to ppp2
#	Oct 29, 2019 - adapted for SCM code (Sarah Hanna)
#       Jan 8, 2020  - moved SCM compilation to Makefile, migrated to ppp4

SHELL = /bin/bash

#FC = ifort

#NETCDFINC_ifort = $(shell nf-config --fflags)  
#NETCDFLIB_ifort = $(shell nf-config --flibs)
#OPTS_ifort = -O0 -fpp -DSCM_PAM -fpe0 -traceback -check all -fp-model precise -init=zero -init=arrays -assume protect_parens -convert big_endian  


#CCCMA flags
FC = gfortran
#OPTS_gfortran = -fbounds-check 
OPTS_gfortran = -O2 -cpp -DSCM_PAM -ffree-form -fbacktrace -fdefault-double-8 -fdefault-real-8 -fcheck=all -fbounds-check -finit-local-zero -fprotect-parens -fconvert=big-endian -fmax-errors=3
NETCDFINC_gfortran = -I/home/opt/NETCDF-4.8.0/GCC/include
NETCDFLIB_gfortran = -L/home/opt/NETCDF-4.8.0/GCC/lib -fPIC -lz -lm -lnetcdf -lnetcdff

LIBNAME    = $(PWD)/libpam_$(FC).a
SCMLIBNAME = $(PWD)/libscm_$(FC).a

.SUFFIXES: $(SUFFIXES) .f90 .F90

.FMODULES = gen/sdtmp_mod.F90 gen/cnevdt_mod.F90 gen/fpdef_mod.F90 gen/mbnds_mod.F90 gen/sdparm_mod.F90 gen/sdcode_mod.F90 \
	    gen/sdphys_mod.F90 gen/sdpio_mod.F90 gen/sdtblf_mod.F90 \
	    cloud/cnparmb_mod.F90 cloud/cnparm_mod.F90 cloud/cnparmt_mod.F90 cloud/scparm_mod.F90 \
	    coag/coadat_mod.F90 dust/duparm1_mod.F90 emis/sdemi_mod.F90 \
	    iface/compar_mod.F90 iface/sdi_mod.F90 iface/sdinfo_mod.F90 rad/rdmod_mod.F90

.FFILES = cloud/ccnact.F90 cloud/ccnc.F90 cloud/ccnpar.F90 cloud/cdncem.F90 cloud/cnbnds.F90 cloud/cncdnca.F90 cloud/cncdncb.F90 cloud/cnextr.F90 \
	  cloud/cnextrp.F90 cloud/cngrw.F90 cloud/cnigge.F90 cloud/cnigwm.F90 cloud/cnintp.F90  \
	  cloud/cnrat.F90 cloud/cnrcal.F90 cloud/cnsbnd.F90 cloud/cntscl.F90 cloud/colleff.F90 cloud/equip.F90 cloud/fillh.F90 cloud/scconf.F90 cloud/scldsp.F90 \
	  cloud/scmicp.F90 cloud/scmom.F90 cloud/scwatm.F90 cloud/sicprd.F90 cloud/suloxi.F90 cloud/swetdep.F90 \
	  coag/coag.F90 coag/coagm.F90 coag/coagn.F90 coag/sdmap.F90 \
	  depo/drydep.F90 depo/grvstl.F90 depo/gspar.F90 depo/vsrad.F90 diag/amdiag.F90 \
	  diag/cndiag.F90 diag/diagflx.F90 diag/diagsdw.F90 diag/extac.F90 diag/intsd.F90 diag/intsdpm.F90 diag/pamd.F90 \
      diag/pamdi.F90 diag/sdfilt.F90 diag/vintsd.F90 \
	  dust/dplaout.F90 dust/dufcc.F90 dust/duinit1.F90 dust/dustem.F90 dust/dustp.F90 \
	  emis/priaem.F90 emis/sdpemi.F90 \
	  gen/agebc.F90 gen/avgtnd.F90 gen/avgtndd.F90 gen/avgtndg.F90 gen/cnconf.F90 gen/cornme.F90 gen/cornmi.F90 \
	  gen/nm2par.F90 gen/nm2pari.F90 gen/nm2parx.F90 gen/nm2pla.F90 gen/pam.F90 gen/pla2nm.F90 \
	  gen/sdaprop.F90 gen/sdconf.F90 gen/sddens.F90 \
	  gen/sdread.F90 gen/sdsum.F90 gen/trc2nm.F90 gen/wrn.F90 gen/xit.F90 gtpconv/bhnucl.F90 \
	  gtpconv/dunnepar.F90 gtpconv/dunucl.F90 gtpconv/grwtrm.F90 gtpconv/gtpcnv.F90 gtpconv/gtsoa.F90 gtpconv/gtss.F90 \
	  gtpconv/pgrpar.F90 gtpconv/pgrwth0.F90 gtpconv/pgrwthc.F90 gtpconv/pgrwthn.F90 gtpconv/pgrwths.F90 gtpconv/tbnucl.F90 \
	  iface/geninit.F90 iface/initphys.F90 iface/pamdiag.F90 iface/pamdriv.F90 iface/sdcopye.F90 iface/sdcopyi.F90 \
	  iface/sdinit.F90 iface/sdinp.F90 iface/trburd.F90 iface/trconc.F90 iface/trnum.F90 \
	  rad/aeromx3data.F90 rad/aeromx3op.F90 rad/dustaerop.F90 rad/effrv.F90 rad/effrve.F90 rad/mvidx.F90 rad/radpare.F90 \
	  rad/radpari.F90 rad/rdconf.F90 rad/ssaltaerop.F90 \
	  seas/ssfcc.F90 seas/ssgen.F90

.SCMMODULES = gen/fpdef_mod.f90 gen/iodatif_mod.f90 gen/iodat_mod.f90 gen/psizes_mod.f90 \
              gen/runinfo_mod.f90 gen/sdphys_mod.f90 gen/trcind_mod.f90 rwflds/wfld_mod.f90

.SCMFILES = chem/sgrdtrac.f90 chem/xtchempam.f90 chem/sunlit_hours_per_day.f90 cloud/cldphys.f90 cloud/statcld.f90 cloud/zcr.f90 depo/drydepg.f90 depo/wetdep4.f90 emis/emidms.f90 \
            gen/initio.f90 gen/trinfo.f90 gen/chkio.f90 gen/wrn.f90 gen/xit.f90 \
            netcdf/rdncdat.f90 netcdf/rdncdatrs.f90 netcdf/rdncdima.f90 netcdf/setncdim.f90 netcdf/setncdimpre.f90 \
            netcdf/setncdimprepam.f90 netcdf/wncdat.f90 netcdf/wncdatrs.f90 \
            rwflds/r0dfld.f90 rwflds/r1dfld.f90 rwflds/r2dfld.f90 rwflds/r3dfld.f90 rwflds/r4dfld.f90 \
            rwflds/w0dfld.f90 rwflds/w1dfld.f90 rwflds/w2dfld.f90 rwflds/w3dfld.f90 rwflds/w4dfld.f90 \
            rwflds/r0dfldrs.f90 rwflds/r1dfldrs.f90 rwflds/r2dfldrs.f90 rwflds/r3dfldrs.f90 rwflds/r4dfldrs.f90 \
            rwflds/w0dfldrs.f90 rwflds/w1dfldrs.f90 rwflds/w2dfldrs.f90 rwflds/w3dfldrs.f90 rwflds/w4dfldrs.f90 rwflds/w1ddim.f90 \
            vrtadv/vadv.f90 vrtdf/abcvdq6.f90 vrtdf/drcoef.f90 vrtdf/implvd7.f90 vrtdf/vrossr.f90 vrtdf/vrtdf.f90

.OFILES   = $(.FFILES:.F90=.o)
.OFILESSCM   = $(.SCMFILES:.f90=.o)

.OMODULES = $(.FMODULES:.F90=.o)
.OMODULESSCM = $(.SCMMODULES:.f90=.o)

.OMODS    = $(.FMODULES:.f90=.mod)

%.o: %.mod

.F90.o:
	@echo "$< =-> $@"
	$(FC) $(OPTS_$(FC)) $(INCLUDE) -c $< -o $@

.f90.o:
	@echo "$< =-> $@"
	$(FC) $(OPTS_$(FC)) $(INCLUDE) -c $< -o $@

.F90.mod:
	@echo "$< =-> $(<D)/$(@F:.mod=.o)"
	$(FC) $(OPTS_$(FC)) -c $< -module $(@D) -o $(<D)/$(@F:.mod=.o)

.f90.mod:
	@echo "$< =-> $(<D)/$(@F:.mod=.o)"
	$(FC) $(OPTS_$(FC)) -c $< -module $(@D) -o $(<D)/$(@F:.mod=.o)

all:
	@echo "Target all stages"
#	$(MAKE) clean
	$(MAKE) pamfast
	$(MAKE) scmfast
	$(MAKE) pamlibrary
	$(MAKE) scmlibrary
	$(MAKE) scm

pamfast:
	@echo "Target fast"
	cd ../; $(MAKE) -f ./SCM/Makefile  $(.OMODULES) INCLUDE=-I.
	cd ../; $(MAKE) -f ./SCM/Makefile -j 16 $(.OFILES) INCLUDE="-I. $(NETCDFINC_$(FC))"

scmfast:
	@echo "Compile SCM files"
	cd scmpam; $(MAKE) -f ../Makefile  $(.OMODULESSCM) INCLUDE=-I.
	cd scmpam; $(MAKE) -f ../Makefile  $(.OFILESSCM) INCLUDE="-I. $(NETCDFINC_$(FC))"

pamlibrary:
	@echo "Target library"
	rm -f $(LIBNAME)
	cd ../; ar r $(LIBNAME) $(.OMODULES) $(.OFILES);

scmlibrary:
	@echo "Target SCM library"
	rm -f $(SCMLIBNAME)
	cd scmpam; ar r $(SCMLIBNAME) $(.OMODULESSCM) $(.OFILESSCM);

scm:
	@echo "Target SCM"
	@echo "Compile i/o list manager"
	$(FC) $(OPTS_$(FC)) configlist.f90 -o configlist
	@echo "Compile the PAM/SCM preprocessor to generate tracer boundary conditions"
	$(FC) $(OPTS_$(FC)) ./preproc_pam.f90 $(LIBNAME) $(SCMLIBNAME) -I../ -I./scmpam/ $(NETCDFINC_$(FC)) $(NETCDFLIB_$(FC)) -o preproc_pam
	@echo "Compile the SCM meteorology preprocessor"
	$(FC) $(OPTS_$(FC)) ./preproc.f90 $(SCMLIBNAME) -I./scmpam/ $(NETCDFINC_$(FC)) $(NETCDFLIB_$(FC)) -o preproc
	@echo "Compile the SCM"
	$(FC) $(OPTS_$(FC)) ./scm_pam.f90 $(LIBNAME) $(SCMLIBNAME) -I../ -I./scmpam/ $(NETCDFINC_$(FC)) $(NETCDFLIB_$(FC)) -o scm_pam

clean:
	@echo "Target clean"
	rm -f $(SCMNAME) $(LIBNAME) $(SCMLIBNAME) preproc_pam preproc scm_pam configlist ./scmpam/*.mod ./scmpam/*/*.o ../*/*.o ../*.mod *.o *.mod ../*__genmod.f90 *__genmod.f90
