!>\file 
!>\brief Transformation of PLA-parameters to number and mass.
!!
!! @author K. von Salzen
!     
!-----------------------------------------------------------------------
      SUBROUTINE PLA2NM (BNUM,BMASS,PN0,PHI0,PSI,PHIS0,DPHI0,DRYDN, &
                         ILGA,LEVA,ISEC)
!
      USE SDPARM, ONLY : R0,YCNST,YNA,YTINY
      USE SDCODE, ONLY : SDINT, SDINT0 
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      INTEGER, INTENT(IN) :: ISEC !< Number of separate aerosol tracers
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DRYDN !< Density of dry aerosol particle \f$[kg/m^3]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PN0 !< First PLA size distribution parameter (\f$n_{0,i}\f$, amplitude)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PSI !< Second PLA size distribution parameter (\f$\psi_{i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHI0  !< Third PLA size distribution parameter (\f$\phi_{0,i}\f$)
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: PHIS0 !< Dry particle size ln(Rp /R0) at the boundaries of the size sections
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: DPHI0 !< Section width
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: BNUM !< Aerosol number concentration \f$[1/kg]\f$
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: BMASS !< Aerosol number concentration \f$[kg/kg]\f$
!
!     INTERNAL WORK VARIABLES
!
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: SDFN,SDFM
      REAL :: RMOM
!
!-----------------------------------------------------------------------
!     * ALLOCATE WORK ARRAY.
!
      ALLOCATE(SDFN(ILGA,LEVA,ISEC))
      ALLOCATE(SDFM(ILGA,LEVA,ISEC))
!
!-----------------------------------------------------------------------
!     * OBTAIN NUMBER AND MASS CONCENTRATIONS FROM INTEGRATION OF
!     * SIZE DISRIBUTION AS DEFINED BY PLA-PARAMETERS.
!
      SDFN=SDINT0(PHI0,PSI,PHIS0,DPHI0,ILGA,LEVA,ISEC)
      BNUM=PN0*SDFN
      RMOM=3.
      SDFM=SDINT(PHI0,PSI,RMOM,PHIS0,DPHI0,ILGA,LEVA,ISEC)
      BMASS=PN0*SDFM*DRYDN*YCNST
!
!-----------------------------------------------------------------------
!     * CHECK WHETHER PLA PARAMETERS ARE VALID AND PRODUCE INVALID
!     * RESULTS IF THAT IS NOT THE CASE.
!
      WHERE ( ABS(SDFN-YNA) <= YTINY .OR. ABS(SDFM-YNA) <= YTINY )
        BNUM=YNA
        BMASS=YNA
      ENDWHERE
!
!-----------------------------------------------------------------------
!     * DEALLOCATE WORK ARRAY.
!
      DEALLOCATE(SDFN)
      DEALLOCATE(SDFM)
!
      END SUBROUTINE PLA2NM
!> \file
!! \subsection ssec_details Details 
!! PRIMARY INPUT/OUTPUT VARIABLES (ARGUMENT LIST):
!! |In/Out | Name   | Details                                                  |
!! |:------|:-------|:---------------------------------------------------------|
!! | O     | BMASS  |  AEROSOL MASS CONCENTRATION (KG/KG)|
!! | O     | BNUM   |  AEROSOL NUMBER CONCENTRATION (1/KG)|
!! | I     | DPHI0  |  SECTION WIDTH|
!! | I     | DRYDN  |  DENSITY OF DRY AEROSOL PARTICLE (KG/M3)|
!! | I     | ILGA   |  NUMBER OF GRID POINTS IN HORIZONTAL DIRECTION|
!! | I     | ISEC   |  NUMBER OF SEPARATE AEROSOL TRACERS|
!! | I     | LEVA   |  NUMBER OF GRID POINTA IN VERTICAL DIRECTION|
!! | I     | PHI0   |  3RD PLA SIZE DISTRIBUTION PARAMETER (MODE SIZE)|
!! | I     | PN0    |  1ST PLA SIZE DISTRIBUTION PARAMETER (AMPLITUDE)|
!! | I     | PHIS0  |  LOWER DRY PARTICLE SIZE (=LOG(R/R0))|
!! | I     | PSI    |  2ND PLA SIZE DISTRIBUTION PARAMETER (WIDTH)|
!! \n\n
!!     SECONDARY INPUT/OUTPUT VARIABLES (VIA MODULES AND COMMON BLOCKS):
!! |In/Out | Name   | Details                                                  |
!! |:------|:-------|:---------------------------------------------------------|
!! | I     | YCNST  |  4*PI/3|
!! | I     | YNA    |  DEFAULT FOR UNDEFINED VALUE|
!!
!!-----------------------------------------------------------------------
