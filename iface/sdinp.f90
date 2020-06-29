!> \file
!> \brief Size distribution data
!!
!! @author Knut von Salzen
!
!-----------------------------------------------------------------------
      SUBROUTINE SDINP(NPNT,KEXTT,KINTT,IMODEE,IMODEI)
!-----------------------------------------------------------------------
!
      USE SDINFO
!
      IMPLICIT NONE
!
      INTEGER, PARAMETER :: NULST=77
      INTEGER, INTENT(OUT) :: NPNT !< Total number of size distributions
      INTEGER, INTENT(OUT) :: KEXTT !< Number of externally mixed species 
      INTEGER, INTENT(OUT) :: KINTT !< Number of internally mixed species
      INTEGER, INTENT(OUT) :: IMODEE !< Number of externally mixed log-normal modes 
      INTEGER, INTENT(OUT) :: IMODEI !< Number of internally mixed log-normal modes
      INTEGER :: IM, KX
      NAMELIST /SDINFB/ SD
      NAMELIST /SDINF/ SDINT,SDEXT
!
      OPEN(NULST,FILE='SDPAR')
      READ(NULST,NML=SDINFB,END=1001)
      REWIND(NULST)
      READ(NULST,NML=SDINF,END=1001)
!
      NPNT=SD%NPNT
      KEXTT=SD%KEXTT
      KINTT=SD%KINTT
      IMODEE=SD%IMODEE
      IMODEI=SD%IMODEI
!
      IF ( KEXTT > 0 ) THEN
        ALLOCATE(CENUM (NPNT,IMODEE,KEXTT))
        ALLOCATE(CESIG (NPNT,IMODEE,KEXTT))
        ALLOCATE(CEMODR(NPNT,IMODEE,KEXTT))
        DO IM=1,IMODEE
        DO KX=1,KEXTT
          CENUM (:,IM,KX)=SDEXT%MODE(IM)%TP(KX)%NUM
          CESIG (:,IM,KX)=SDEXT%MODE(IM)%TP(KX)%SIG
          CEMODR(:,IM,KX)=SDEXT%MODE(IM)%TP(KX)%MODR
        ENDDO
        ENDDO
      ENDIF
      IF ( KINTT > 0 ) THEN
        ALLOCATE(CINUM (NPNT,IMODEI))
        ALLOCATE(CISIG (NPNT,IMODEI))
        ALLOCATE(CIMODR(NPNT,IMODEI))
        ALLOCATE(CIMFR (NPNT,IMODEI,KINTT))
        DO IM=1,IMODEI
          CINUM (:,IM)=SDINT%MODE(IM)%NUM
          CISIG (:,IM)=SDINT%MODE(IM)%SIG
          CIMODR(:,IM)=SDINT%MODE(IM)%MODR
          DO KX=1,KINTT
            CIMFR(:,IM,KX)=SDINT%MODE(IM)%TP(KX)%MFR
          ENDDO
        ENDDO
      ENDIF
!
      CLOSE(NULST)
!
      RETURN
 1001 CALL XIT('SDINP',-1)
!
      END SUBROUTINE SDINP
