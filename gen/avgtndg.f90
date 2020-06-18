!>\file
!>\brief Time-averaged tendencies for aerosol uptake of gas-phase species.
!>       Instantaneously calculated tendencies are averaged and saved.
!>       Results are subsequently scaled to allow updates to PAM tracers
!>       on a per-time-step basis.
!!
!! @author K. von Salzen
!
!-----------------------------------------------------------------------  
      SUBROUTINE AVGTNDG(SCF,DGDT,SGPR,PGVB,PGCB,PGMB,GCNC,DT, &
                         KOUNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
!-----------------------------------------------------------------------
!     HISTORY:
!     --------
!     * DEC 29/2010 - K.VONSALZEN   NEW.
!
!-----------------------------------------------------------------------
!
      USE SDPARM
!
      IMPLICIT NONE
!
      INTEGER, INTENT(IN) :: ILGA !< Number of grid points in the horizontal direction
      INTEGER, INTENT(IN) :: LEVA !< Number of grid points in the vertical direction
      REAL, INTENT(IN) :: DT !< Model time step \f$[s]\f$
      INTEGER, INTENT(IN) :: KOUNT !< Time step number
      INTEGER, INTENT(IN) :: ICFRQ !< Number of time steps between calls of activation code
      INTEGER, INTENT(IN) :: IAVGPRD !< Number of time steps in averaging time period 
      INTEGER, INTENT(IN) :: IUPDATP !< Number of time steps between updates of averaged results
      INTEGER, INTENT(IN) :: NRMFLD !< Maximum number of fields for averaging of results 
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: SCF !< Scaling factor
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: PGVB !< PLA internal array
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD) :: PGMB !< PLA internal array
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,NRMFLD) :: PGCB !< PLA internal array
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: DGDT !< Gas-phase tendency \f$[kg/kg/sec]\f$  
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: SGPR !< Gas-phase production rate \f$[kg/kg/sec]\f$
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: GCNC !< Gas-phase concentration
!
!     INTERNAL WORK VARIABLES
!
      REAL, DIMENSION(ILGA,LEVA) :: PGVM
      REAL, DIMENSION(ILGA,LEVA,NRMFLD) :: PGMM
      INTEGER, DIMENSION(ILGA,LEVA,NRMFLD) :: PGCM
      INTEGER :: NRMFLDL, IND, IOFF
!
!-----------------------------------------------------------------------
!
      IF ( MOD(KOUNT,ICFRQ) /= 0 ) THEN
        DGDT=YNA
      ENDIF
!
!     * RETRIEVE MEAN AND ACCUMULATED RESULT AND COUNTER FROM
!     * PREVIOUS TIME STEP.
!
      PGVM=PGVB
      PGCM=PGCB
      PGMM=PGMB
!
!     * LOOP OVER ALL FIELDS INVOLVED IN CALCULATION OF RUNNING
!     * MEAN RESULTS.
!
      NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
      DO IND=1,NRMFLDL
        IOFF=(KOUNT+IAVGPRD-1)-(IND-1)*IUPDATP
        IF ( IOFF >= 1 .AND. MOD(IOFF,IAVGPRD)==0 ) THEN
!
!         * RUNNING MEAN TENDENCIES.
!
          WHERE ( PGCM(:,:,IND) > 0 )
            PGVM(:,:)=PGMM(:,:,IND)/REAL(PGCM(:,:,IND))
          ELSEWHERE
            PGVM(:,:)=YNA
          ENDWHERE
!
!         * RESET ACCUMULATED RESULT AND COUNTER.
!
          PGMM(:,:,IND)=0.
          PGCM(:,:,IND)=0
        ENDIF
!
!       * ACCUMULATE INSTANTANEOUS RESULT AND ADVANCE COUNTER.
!
        WHERE ( ABS(DGDT(:,:)-YNA) > YTINY )
          PGMM(:,:,IND)=PGMM(:,:,IND)+(DGDT(:,:)-SGPR(:,:))
          PGCM(:,:,IND)=PGCM(:,:,IND)+1
        ENDWHERE
      ENDDO
!
!     * SAVE MEAN AND ACCUMULATED RESULTS AND COUNTER.
!
      PGVB=PGVM
      PGCB=PGCM
      PGMB=PGMM
!
!     * RESTORE TENDENCIES TO MEAN VALUES.
!
      DGDT=PGVM+SGPR
!
!     * SCALE AEROSOL UPTAKE TENDENCIES TO AVOID NEGATIVE
!     * CONCENTRATIONS, IF NECESSARY.
!
      WHERE ( DGDT(:,:) < -YSMALL )
        SCF(:,:)=MIN(SCF(:,:),MAX(0., &
                             -(GCNC(:,:)+SGPR(:,:)*DT)/(DT*PGVM(:,:))))
      ENDWHERE
!
      END SUBROUTINE AVGTNDG
