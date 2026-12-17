c======================================================================
c
c !IROUTINE: capecalc3d -- Calculate CAPE and CIN
c
c !DESCRIPTION:
c
c   If i3dflag=1, this routine calculates CAPE and CIN (in m**2/s**2,
c   or J/kg) for every grid point in the entire 3D domain (treating
c   each grid point as a parcel).  If i3dflag=0, then it
c   calculates CAPE and CIN only for the parcel with max theta-e in
c   the column, (i.e. something akin to Colman's MCAPE). 
c
c   In the case of i3dflag=0,
c   CAPE and CIN are 2D fields that are placed in the k=mkzh slabs of
c   the cape and cin arrays.  Also, if i3dflag=0, LCL and LFC heights
c   are put in the k=mkzh-1 and k=mkzh-2 slabs of the cin array.
c
c ASSUMPTIONS:
c
c !REVISION HISTORY:
c     2005-May-15 - Mark T. Stoelinga - oringinal version from RIP4
c     2005-Nov-28 - J. Schramm - modified to run outside of RIP4 with
c     2012-Jul-18 - M. Haley - modified to change/add missing value.
c                                NCL
c     2016-Aug-26 - K. Hoogewind - modify to use pressure level data
c                                  appropriately (requires sfc T/Q)
c     2021-Jan-8  - K. Hoogewind - modified to output EL height and T
c     2021-Jan-20 - K. Hoogewind - added sb/ml 3km cape, mucape 0 to
c                                  -20C
c     2023-Mar-1  - V. Gensini - added support for 4D (time loop)
c     2026-May-18 - R. Fritzen - added DCAPE (I3DFLAG = 7)
c     2026-Jun-16 - R. Fritzen - Refactored to split parcel selection
c                                  and CAPE engines
c     2026-Nov-1  - R. Fritzen - Added Effective Layer Search                             


c-------------------------------------------------------------------
c  SUBROUTINE SELECTPARCEL(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,SFQVP,
c     +                       I3DFLAG,T,I,J,MIY,MJX,MKZH,MT,KPAR1,
c     +                       KPAR2,QVPPARI,TMKPARI,PRSPARI,GHTPARI)
c
c INPUT:
c---------
c PRS(MT,MKZH,MJX,MIY): Pressure levels (hPa)
c TMK(MT,MKZH,MJX,MIY): Temperature on levels (K)
c QVP(MT,MKZH,MJX,MIY): Mixing ratio (kg/kg)
c GHT(MT,MKZH,MJX,MIY): Geopotential height (m)
c TER(MJX,MIY)        : Terrain height (m)
c SFP(MT,MJX,MIY)     : Surface pressure (hPa)
c SFTMK(MT,MJX,MIY)   : Near-surface temperature (e.g., 2m) (K)
c SFQVP(MT,MJX,MIY)   : Near-surface mixing ratio (e.g., 2m) (kg/kg)
c           I3DFLAG: 0:MUcape,1:sfc cape,2:MLcape (raise from sfc)
c                    3: MLCAPE (raise mid layer),4:0-3 km sbcape
c                    5: 0-3 km MLCAPE, 6: MUCAPE 0 to -20C
c                    7: Downdraft CAPE
c     
c
c OUTPUT:
c---------
c
c QVPPARI(MT,MJX,MIY) : Mixing ratio of selected parcel (kg/kg)
c TMKPARI(MT,MJX,MIY) : Temperature of selected parcel (K)
c PRSPARI(MT,MJX,MIY) : Pressure of selected parcel (hPa)
c GHTPARI(MT,MJX,MIY) : G. Height of selected parcel (m)
c
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c NOTE: This routine does not handle missing values (they will be 
c       passed in as if they were real values).
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      SUBROUTINE SELECTPARCEL(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,SFQVP,
     +     I3DFLAG,T,I,J,MIY,MJX,MKZH,MT,KPAR1,KPAR2,QVPPARI,
     +     TMKPARI,PRSPARI,GHTPARI)
      IMPLICIT NONE
      INTEGER MIY,MJX,MKZH,MT,I3DFLAG,I,J,K,T,KLEV,KK
      DOUBLE PRECISION PRS(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TMK(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION QVP(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION GHT(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TER(MIY,MJX)
      DOUBLE PRECISION SFP(MT,MIY,MJX)
      DOUBLE PRECISION SFTMK(MT,MIY,MJX)
      DOUBLE PRECISION SFQVP(MT,MIY,MJX)
      INTEGER KPAR1,KPAR2 
      DOUBLE PRECISION GHTPARI,QVPPARI,PRSPARI,TMKPARI
 
      DOUBLE PRECISION Q,E,P,T1,ETH,ETHMAX,ETHMIN,TLCL
      DOUBLE PRECISION CP,EPS,GAMMA,GAMMAMD,RGAS,RGASMD,TLCLC1,TLCLC2,
     +                 TLCLC3,TLCLC4,CPMD  
      DOUBLE PRECISION PAVG,TH,SFTH,TOTTHE,TOTQVP,TOTPRS
      DOUBLE PRECISION THTECON1,THTECON2,THTECON3

c Constants
C hPa
      EPS = 0.622D0
C J/K/kg
      RGAS = 287.04D0
C  J/K/kg  Note: not using Bolton's value of 1005.7
      CP = 1004.D0
      GAMMA = RGAS/CP
C  cp_moist=cp*(1.+cpmd*qvp)
      CPMD = .887D0
C  rgas_moist=rgas*(1.+rgasmd*qvp)
      RGASMD = .608D0
C  gamma_moist=gamma*(1.+gammamd*qvp)
      GAMMAMD = RGASMD - CPMD
      TLCLC1 = 2840.D0
      TLCLC2 = 3.5D0
      TLCLC3 = 4.805D0
      TLCLC4 = 55.D0
C  K
      THTECON1 = 3376.D0
      THTECON2 = 2.54D0
      THTECON3 = .81D0

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc                  SURFACE CAPE                             ccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      IF ((I3DFLAG.EQ.1).OR.(I3DFLAG.EQ.4)) THEN
c set parcel to near surface values(top down ordered Z dim)
         KPAR1 = MKZH
         KPAR2 = MKZH
         QVPPARI = SFQVP(T,I,J)
         TMKPARI = SFTMK(T,I,J)
         PRSPARI = SFP(T,I,J)
         GHTPARI = TER(I,J)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc                  MOST UNSTABLE CAPE                       ccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      ELSE IF ((I3DFLAG.EQ.0).OR.(I3DFLAG.EQ.6)) THEN
c        Find parcel with max theta-e in lowest 3 km AGL.
         Q = MAX(SFQVP(T,I,J),1.D-15)
         E = SFQVP(T,I,J)*SFP(T,I,J)/ (EPS+SFQVP(T,I,J))
         TLCL = TLCLC1/ (LOG(SFTMK(T,I,J)**TLCLC2/E)-TLCLC3) +
     +            TLCLC4
c                set ETHMAX to surface theta-e
         ETHMAX = SFTMK(T,I,J)* (1000.D0/SFP(T,I,J))**
     +            (GAMMA* (1.D0+GAMMAMD*Q))*
     +             EXP((THTECON1/TLCL-THTECON2)*Q*
     +            (1.D0+THTECON3*Q))
         KLEV = MKZH
         DO K = MKZH,1,-1
c                top down approach
            IF (((GHT(K,T,I,J)-TER(I,J).LE.3000.D0)
     +          .AND.(GHT(K,T,I,J)-TER(I,J).GE.0.D0))
     +          .AND.((PRS(K,T,I,J)).LE.(SFP(T,I,J)))) THEN 
               Q = MAX(QVP(K,T,I,J),1.D-15)
               T1 = TMK(K,T,I,J)
               P = PRS(K,T,I,J)
               E = Q*P/ (EPS+Q)
               TLCL = TLCLC1/ (LOG(T1**TLCLC2/E)-TLCLC3) + TLCLC4
               ETH = T1* (1000.D0/P)**
     +               (GAMMA* (1.D0+GAMMAMD*Q))*
     +                EXP((THTECON1/TLCL-THTECON2)*Q*
     +                (1.D0+THTECON3*Q))

               IF (ETH.GT.ETHMAX) THEN
                   KLEV = K
                   ETHMAX = ETH
               END IF
            END IF

         END DO
         KPAR1 = KLEV
         KPAR2 = KLEV
c   34    CONTINUE
c   35    CONTINUE
         IF (KLEV.EQ.MKZH) THEN
             QVPPARI = SFQVP(T,I,J)
             TMKPARI = SFTMK(T,I,J)
             PRSPARI = SFP(T,I,J)
             GHTPARI = TER(I,J)
         ELSE
             QVPPARI = QVP(KPAR1,T,I,J) 
             TMKPARI = TMK(KPAR1,T,I,J)
             PRSPARI = PRS(KPAR1,T,I,J)
             GHTPARI = GHT(KPAR1,T,I,J)
         END IF
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc                100 mb MIXED-LAYER CAPE                    ccc
ccc      Lift from surface with layer average properties      ccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
         ELSE IF (I3DFLAG.EQ.2) THEN
c           Find avg parcel properties in lowest 100mb.
            TOTTHE = 0.D0
            TOTQVP = 0.D0
            TOTPRS = 0.D0
            PAVG = 0.D0
            KK = 0
            KLEV = 0

            DO K = MKZH,1,-1
c           top down approach
               IF ((PRS(K,T,I,J).GE.((SFP(T,I,J)-100.D0)))) THEN
                  P = PRS(K,T,I,J)
                  TOTPRS = TOTPRS + P
                  Q = MAX(QVP(K,T,I,J),1.D-15)
                  TH = TMK(K,T,I,J)* (1000.D0/P)**
     +                 (GAMMA* (1.D0+GAMMAMD*Q))
                  KLEV = KLEV + K
                  TOTQVP = TOTQVP + Q
                  TOTTHE = TOTTHE + TH
                  KK = KK + 1
               END IF
            END DO
            SFTH = SFTMK(T,I,J)* (1000.D0/SFP(T,I,J))**
     +             (GAMMA* (1.D0+GAMMAMD*SFQVP(T,I,J)))
            KPAR1 = INT(KLEV/KK)
            KPAR2 = INT(KLEV/KK)
c            UPP computes MLCAPE as lifting from level of lyr avg
            PAVG = (TOTPRS+SFP(T,I,J))/(KK+1)
            PRSPARI = PAVG
            GHTPARI = (GHT(KPAR1,T,I,J)+TER(I,J))/2
c
            QVPPARI = (TOTQVP+SFQVP(T,I,J))/(KK+1)
            TMKPARI = ((TOTTHE+SFTH)/(KK+1))*
     +                 (PAVG/1000.D0)** (GAMMA*
     +                 (1.D0+GAMMAMD*QVPPARI))
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc                100 mb MIXED-LAYER CAPE                    ccc
ccc      Lift from mid-layer with layer average properties    ccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
         ELSE IF ((I3DFLAG.EQ.3).OR.(I3DFLAG.EQ.5)) THEN
c           Find avg parcel properties in lowest 100mb.
            TOTTHE = 0.D0
            TOTQVP = 0.D0
            TOTPRS = 0.D0
            PAVG = 0.D0
            KK = 0
            KLEV = 0

            DO K = MKZH,1,-1
c              top down approach
               IF ((PRS(K,T,I,J).GE.((SFP(T,I,J)-100.D0)))) THEN
                  P = PRS(K,T,I,J)
                  TOTPRS = TOTPRS + P
                  Q = MAX(QVP(K,T,I,J),1.D-15)
                  TH = TMK(K,T,I,J)* (1000.D0/P)**
     +                 (GAMMA* (1.D0+GAMMAMD*Q))
                  KLEV = KLEV + K
                  TOTQVP = TOTQVP + Q
                  TOTTHE = TOTTHE + TH
                  KK = KK + 1
               END IF
            END DO
            SFTH = SFTMK(T,I,J)* (1000.D0/SFP(T,I,J))**
     +             (GAMMA* (1.D0+GAMMAMD*SFQVP(T,I,J)))
            KPAR1 = MKZH
            KPAR2 = MKZH
c           Changed PAVG to be surface pressure
            PAVG = SFP(T,I,J)
            PRSPARI = SFP(T,I,J)
            GHTPARI = TER(I,J)
c
            QVPPARI = (TOTQVP+SFQVP(T,I,J))/(KK+1)
            TMKPARI = ((TOTTHE+SFTH)/(KK+1))*
     +                 (PAVG/1000.D0)** (GAMMA*
     +                 (1.D0+GAMMAMD*QVPPARI))
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc                         Downdraft CAPE                    ccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
         ELSE IF (I3DFLAG.EQ.7) THEN
c           Find the minimum theta-e between 500 - 700
            ETHMIN = 1.D9
            KLEV = 1
            DO K = 1,MKZH
               P = PRS(K,T,I,J)
               IF ((P.GE.500.D0).AND.(P.LE.700.D0)) THEN
                  Q = MAX(QVP(K,T,I,J),1.D-15)
                  T1 = TMK(K,T,I,J)
                  E = Q*P/(EPS+Q)
                  
                  TLCL = TLCLC1 /
     +                   (LOG(T1**TLCLC2/E)-TLCLC3)
     +                   + TLCLC4
                  ETH = T1*(1000.D0/P)**
     +                  (GAMMA*(1.D0+GAMMAMD*Q))*
     +                  EXP((THTECON1/TLCL-THTECON2)
     +                  *Q*(1.D0+THTECON3*Q))
                  IF (ETH.LT.ETHMIN) THEN
                     ETHMIN = ETH
                     KLEV = K
                  END IF
               END IF
            END DO  
            KPAR1 = KLEV
            KPAR2 = KLEV
            
            QVPPARI = QVP(KLEV,T,I,J)
            TMKPARI = TMK(KLEV,T,I,J)
            PRSPARI = PRS(KLEV,T,I,J)
            GHTPARI = GHT(KLEV,T,I,J)
                  
         END IF
c
      RETURN
      END
c      			  

c-------------------------------------------------------------------
c     SUBROUTINE PARCELCAPE(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,I3DFLAG,
c    +     T,I,J,MIY,MJX,MKZH,MT,KPAR1,KPAR2,QVPPARI,TMKPARI,PRSPARI,
c    +     GHTPARI,PSADITHTE,PSADIPRS,PSADITMK,CAPEOUT,CINOUT,LCLOUT,
c    +     LFCOUT,ELOUT,PGHTOUT,LCLTOUT,ELTOUT,KLCLOUT,KLFCOUT,KELOUT)
c
c INPUT:
c---------
c PRS(MT,MKZH,MJX,MIY): Pressure levels (hPa)
c TMK(MT,MKZH,MJX,MIY): Temperature on levels (K)
c QVP(MT,MKZH,MJX,MIY): Mixing ratio (kg/kg)
c GHT(MT,MKZH,MJX,MIY): Geopotential height (m)
c TER(MJX,MIY)        : Terrain height (m)
c SFP(MT,MJX,MIY)     : Surface pressure (hPa)
c SFTMK(MT,MJX,MIY)   : Near-surface temperature (e.g., 2m) (K)
c SFQVP(MT,MJX,MIY)   : Near-surface mixing ratio (e.g., 2m) (kg/kg)
c           I3DFLAG: 0:MUcape,1:sfc cape,2:MLcape (raise from sfc)
c                    3: MLCAPE (raise mid layer),4:0-3 km sbcape
c                    5: 0-3 km MLCAPE, 6: MUCAPE 0 to -20C
c                    7: Downdraft CAPE
c QVPPARI(MT,MJX,MIY) : Mixing ratio of selected parcel (kg/kg)
c TMKPARI(MT,MJX,MIY) : Temperature of selected parcel (K)
c PRSPARI(MT,MJX,MIY) : Pressure of selected parcel (hPa)
c GHTPARI(MT,MJX,MIY) : G. Height of selected parcel (m)     
c
c OUTPUT:
c---------
c CAPEOUT(MT,MJX,MIY) : Conv Avail Pot Energy (J/kg)
c CINOUT(MT,MJX,MIY)  : Conv Inhibition (J/kg)
c LCLOUT(MT,MJX,MIY)  : Lift Cond Level (m)
c LFCOUT(MT,MJX,MIY)  : Level of Free Conv. (m)
c ELOUT(MT,MJX,MIY)   : Equil. Level (m)
c PGHTOUT(MT,MJX,MIY) : Height of the parcel (m)
c LCLTOUT(MT,MJX,MIY) : Temperature at LCL (K)
c ELTOUT(MT,MJX,MIY)  : Temperature at EL (K)
c KLCLOUT(MT,MJX,MIY) : Vertical index of LCL (int)
c KLFCOUT(MT,MJX,MIY) : Vertical index of LFC (int)
c KELOUT(MT,MJX,MIY)  : Vertical index of EL (int)

c
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c NOTE: This routine does not handle missing values (they will be 
c       passed in as if they were real values).
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      SUBROUTINE PARCELCAPE(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,I3DFLAG,
     +     T,I,J,MIY,MJX,MKZH,MT,KPAR1,KPAR2,QVPPARI,TMKPARI,PRSPARI,
     +     GHTPARI,PSADITHTE,PSADIPRS,PSADITMK,CAPEOUT,CINOUT,LCLOUT,
     +     LFCOUT,ELOUT,PGHTOUT,LCLTOUT,ELTOUT,KLCLOUT,KLFCOUT,KELOUT)

      IMPLICIT NONE
      INTEGER MIY,MJX,MKZH,MT,I3DFLAG,I,J,K,T
      INTEGER KPAR1,KPAR2,KK,ILCL,KLCL,KLFC,KEL
      INTEGER KMAX,KSTART,KEND,KSTEP,KPAR
      DOUBLE PRECISION PRS(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TMK(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION QVP(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION GHT(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TER(MIY,MJX)
      DOUBLE PRECISION SFP(MT,MIY,MJX)
      DOUBLE PRECISION SFTMK(MT,MIY,MJX)
      DOUBLE PRECISION PSADITHTE(150),PSADIPRS(150),PSADITMK(150,150)
      DOUBLE PRECISION QVPPARI
      DOUBLE PRECISION TMKPARI
      DOUBLE PRECISION PRSPARI
      DOUBLE PRECISION GHTPARI
      DOUBLE PRECISION CAPEOUT,CINOUT,LCLOUT,LFCOUT,ELOUT
      DOUBLE PRECISION PGHTOUT,LCLTOUT,ELTOUT
      INTEGER KLCLOUT,KLFCOUT,KELOUT

      DOUBLE PRECISION CP,EPS,GAMMA,GAMMAMD
      DOUBLE PRECISION RGAS,RGASMD
      DOUBLE PRECISION TLCLC1,TLCLC2,TLCLC3,TLCLC4
      DOUBLE PRECISION CPMD,THTECON1,THTECON2,THTECON3
      DOUBLE PRECISION CELKEL,EZERO,ESLCON1,ESLCON2
      DOUBLE PRECISION GRAV,XLV,ES,QS

      DOUBLE PRECISION E,TLCL,ZLCL
      DOUBLE PRECISION VIRTUAL,WETBULB
      DOUBLE PRECISION CPM,ETHPARI,GAMMAM
      DOUBLE PRECISION FACDEN,FAC1,FAC2,QVPLIFT,TMKLIFT,TVENV,TVLIFT,
     +                 GHTLIFT
      DOUBLE PRECISION ESLIFT,TMKENV,QVPENV,TONPSADIABAT
      DOUBLE PRECISION BENAMIN,BENAMIN1,DZ,CMSG

      DOUBLE PRECISION BUOY(150),ZREL(150),BENACCUM(150),PTMP(150),
     +                 BENACCUM2(150),PAREA(150),NAREA(150)

c Constants
      CELKEL = 273.15D0
      GRAV = 9.81D0
C hPa
      EZERO = 6.112D0
      ESLCON1 = 17.67D0
      ESLCON2 = 29.65D0
      EPS = 0.622D0
C J/kg
      XLV = 2.5D6
C J/K/kg
      RGAS = 287.04D0
C  J/K/kg  Note: not using Bolton's value of 1005.7
      CP = 1004.D0
      GAMMA = RGAS/CP
C  cp_moist=cp*(1.+cpmd*qvp)
      CPMD = .887D0
C  rgas_moist=rgas*(1.+rgasmd*qvp)
      RGASMD = .608D0
C  gamma_moist=gamma*(1.+gammamd*qvp)
      GAMMAMD = RGASMD - CPMD
      TLCLC1 = 2840.D0
      TLCLC2 = 3.5D0
      TLCLC3 = 4.805D0
      TLCLC4 = 55.D0
C  K
      THTECON1 = 3376.D0
      THTECON2 = 2.54D0
      THTECON3 = .81D0

      PGHTOUT = GHTPARI - TER(I,J)

      CAPEOUT = 0.D0
      CINOUT  = 0.D0
      
      LCLOUT  = -9999.D0
      LFCOUT  = -9999.D0
      ELOUT   = -9999.D0
      
      LCLTOUT = -9999.D0
      ELTOUT  = -9999.D0
      
      KLCLOUT = -9999
      KLFCOUT = -9999
      KELOUT  = -9999
      DO KPAR = KPAR1,KPAR2
c
c   Calculate temperature and moisture properties of parcel
c     (Note, qvppari and tmkpari already calculated for each case.)
c
         GAMMAM = GAMMA* (1.D0+GAMMAMD*QVPPARI)
         CPM = CP* (1.D0+CPMD*QVPPARI)
         E = MAX(1.D-20,QVPPARI*PRSPARI/ (EPS+QVPPARI))
         TLCL = TLCLC1/ (LOG(TMKPARI**TLCLC2/E)-TLCLC3) +
     +          TLCLC4
         ETHPARI = TMKPARI* (1000.D0/PRSPARI)**
     +             (GAMMA* (1.D0+GAMMAMD*QVPPARI))*
     +             EXP((THTECON1/TLCL-THTECON2)*QVPPARI*
     +             (1.D0+THTECON3*QVPPARI))
         ZLCL = GHTPARI + (TMKPARI-TLCL)/ (GRAV/CPM)
c
c   Calculate buoyancy and relative height of lifted parcel at
c   all levels, and store in bottom up arrays.  Add a level at the LCL,
c   and at all points where buoyancy is zero.
c
C  for arrays that go bottom to top
         KK = 0
         ILCL = 0
c
c      initial parcel already saturated or supersaturated.
c		 
         IF (GHTPARI.GE.ZLCL) THEN
            ILCL = 2
            KLCL = 1
         END IF
         IF (I3DFLAG.EQ.7) THEN
            KSTART = KPAR
            KEND   = MKZH
            KSTEP  = 1
            ILCL = 2
            KLCL = 1
            ZLCL = GHTPARI                  
         ELSE
            KSTART = KPAR
            KEND   = 1
            KSTEP  = -1
         END IF
         DO K = KSTART,KEND,KSTEP
            IF ((I3DFLAG.EQ.7 .AND.
     +          GHT(K,T,I,J).GE.TER(I,J))
     +          .OR.
     +          (I3DFLAG.NE.7 .AND.
     +          PRS(K,T,I,J).LE.SFP(T,I,J))) THEN
C  for arrays that go bottom to top
   33          KK = KK + 1
C  DCAPE Calculation
               IF (I3DFLAG.EQ.7) THEN
                  IF (K.EQ.KPAR) THEN
                     TMKLIFT = WETBULB(TMKPARI,PRS(KPAR,T,I,J),
     +                                 QVPPARI)
                     QVPLIFT = QVPPARI
                  ELSE
                     DZ = ABS(GHT(K-1,T,I,J)-GHT(K,T,I,J))
c Saturation vapor pressure using Bolton's Approximation
                     ES = 6.112D0*EXP(17.67D0*
     +                    (TMKLIFT-273.15D0)/
     +                    (TMKLIFT-29.65D0))
c Saturation mixing ratio
                     QS = EPS*ES/(PRS(K,T,I,J)-ES)
c Moist adiabatic lapse rate
                     GAMMAM = GRAV*
     +                      (1.D0+(XLV*QS)/
     +                      (RGAS*TMKLIFT))/(CP+
     +                      (XLV*XLV*QS*EPS)/
     +                      (RGAS*TMKLIFT*
     +                       TMKLIFT))
c There is a slight dampening factor here to account for agressive
c  parcel warming during ascent. This more closely matches iterative
c  methods instead of exact Euler-based integration
                     TMKLIFT = TMKLIFT+0.85D0*GAMMAM*DZ
                     QVPLIFT = MIN(QVPPARI,QS)
                  END IF
                  TMKENV = TMK(K,T,I,J)
                  TVENV = VIRTUAL(TMKENV,QVP(K,T,I,J))
                  TVLIFT = VIRTUAL(TMKLIFT,QVPLIFT)
                  GHTLIFT = GHT(K,T,I,J)
               ELSE
C  model level is below LCL					  
                  IF (GHT(K,T,I,J).LT.ZLCL) THEN
                     QVPLIFT = QVPPARI
                     TMKLIFT = TMKPARI - GRAV/CPM*
     +                       (GHT(K,T,I,J)-GHTPARI)
                     TMKENV = TMK(K,T,I,J)
                     TVENV = VIRTUAL(TMK(K,T,I,J),QVP(K,T,I,J))
                     TVLIFT = VIRTUAL(TMKLIFT,QVPLIFT)
                     GHTLIFT = GHT(K,T,I,J)
                  ELSE IF (GHT(K,T,I,J).GE.ZLCL .AND.
     +                     ILCL.EQ.0) THEN
c
c     This model level and previous model level straddle the LCL,
c     so first create a new level in the bottom-up array, at the LCL.
c
                     TMKLIFT = TLCL
                     QVPLIFT = QVPPARI
                     FACDEN = GHT(K,T,I,J) - GHT(K+1,T,I,J)
                     FAC1 = (ZLCL-GHT(K+1,T,I,J))/FACDEN
                     FAC2 = (GHT(K,T,I,J)-ZLCL)/FACDEN
                     TMKENV = TMK(K+1,T,I,J)*FAC2+
     +                        TMK(K,T,I,J)*FAC1
                     QVPENV = QVP(K+1,T,I,J)*FAC2+
     +                        QVP(K,T,I,J)*FAC1
                     TVENV = VIRTUAL(TMKENV,QVPENV)
                     TVLIFT = VIRTUAL(TMKLIFT,QVPLIFT)
                     GHTLIFT = ZLCL
                     ILCL = 1
                  ELSE
                     TMKLIFT = TONPSADIABAT(ETHPARI,
     +                         PRS(K,T,I,J), PSADITHTE,
     +                         PSADIPRS, PSADITMK, GAMMA)
                     ESLIFT = EZERO*EXP(ESLCON1* 
     +                        (TMKLIFT-CELKEL)/
     +                        (TMKLIFT-ESLCON2))
                     QVPLIFT = EPS*ESLIFT/ 
     +                        (PRS(K,T,I,J)-ESLIFT)
                     TMKENV = TMK(K,T,I,J)
                     TVENV = VIRTUAL(TMK(K,T,I,J),
     +                       QVP(K,T,I,J))
                     TVLIFT = VIRTUAL(TMKLIFT,QVPLIFT)
                     GHTLIFT = GHT(K,T,I,J)
                  END IF
               END IF
C  buoyancy
               BUOY(KK) = GRAV*(TVLIFT-TVENV)/TVENV 
               ZREL(KK) = GHTLIFT - GHTPARI
               PTMP(KK) = TMKENV
               IF ((I3DFLAG.NE.7).AND.(KK.GT.1).AND.
     +             (BUOY(KK)*BUOY(KK-1).LT.0.0D0)) THEN
c
c   Parcel ascent curve crosses sounding curve, so create a new level
c   in the bottom-up array at the crossing.
c
                  KK = KK + 1
                  BUOY(KK) = BUOY(KK-1)
                  ZREL(KK) = ZREL(KK-1)
                  BUOY(KK-1) = 0.D0
                  ZREL(KK-1) = ZREL(KK-2) +
     +                         BUOY(KK-2)/ (BUOY(KK-2)-
     +                         BUOY(KK))* (ZREL(KK)-ZREL(KK-2))
               END IF
               IF (ILCL.EQ.1) THEN
                  KLCL = KK
                  ILCL = 2
                  GO TO 33
               END IF
            END IF
         END DO
         KMAX = KK
c
c   If no LCL was found, set klcl to kmax.  It is probably not really
c   at kmax, but this will make the rest of the routine behave
c   properly.
c
         IF (ILCL.EQ.0) KLCL=KMAX
c
c   Get the accumulated buoyant energy from the parcel's starting
c   point, at all levels up to the top level.
c
            BENACCUM(1) = 0.0D0
            BENACCUM2(1) = 0.0D0
            PAREA(1) = 0.0D0
            NAREA(1) = 0.0D0
            BENAMIN = 0.0D0
            BENAMIN1 = 0.0D0
            DO K = 2,KMAX
                IF (I3DFLAG.EQ.7) THEN
                   DZ = ZREL(K-1)-ZREL(K)

                   IF ((BUOY(K).LT.0.D0).OR.
     +                 (BUOY(K-1).LT.0.D0)) THEN

                       CAPEOUT=CAPEOUT
     +                    -0.5D0*DZ*
     +                    (MIN(BUOY(K-1),0.D0)
     +                    +MIN(BUOY(K),0.D0))

                   END IF 
                ELSE IF (I3DFLAG.EQ.1) THEN
                    DZ = ABS(ZREL(K)-ZREL(K-1))
                    BENACCUM(K) = BENACCUM(K-1) +
     +                    .5D0*DZ* (BUOY(K-1)+BUOY(K))
                ELSE IF ((I3DFLAG.EQ.4).OR.(I3DFLAG.EQ.5)) THEN
                    IF ((ZREL(K)-TER(I,J)).LE.3000.D0) THEN
                       DZ = ABS(ZREL(K)-ZREL(K-1))
                       BENACCUM(K) = BENACCUM(K-1) +
     +                   .5D0*DZ* (BUOY(K-1)+BUOY(K)) 
                    ELSE
                       BENACCUM(K) = BENACCUM(K-1)
                    END IF
                ELSE IF (I3DFLAG.EQ.6) THEN
                    IF (((PTMP(K)).GE.253.15D0).AND.
     &                   ((PTMP(K)).LE.273.15D0)) THEN
                         DZ = ABS(ZREL(K)-ZREL(K-1))
                         BENACCUM(K) = BENACCUM(K-1) +
     +                     .5D0*DZ* (BUOY(K-1)+BUOY(K))
                    ELSE
                       BENACCUM(K) = BENACCUM(K-1)
                    END IF
                ELSE
                    DZ = ABS(ZREL(K)-ZREL(K-1))
                    BENACCUM(K) = BENACCUM(K-1) +
     +                   .5D0*DZ* (BUOY(K-1)+BUOY(K))
                END IF
                BENAMIN = MIN(BENAMIN,BENACCUM(K))
                IF (BUOY(K).LE.0.0D0) THEN
                    BENACCUM2(K) = BENAMIN
                    DZ = ZREL(K) - ZREL(K-1)
                    NAREA(K)=NAREA(K-1)-ABS(BENACCUM(K)
     +                      - BENACCUM(K-1))
                    PAREA(K) = PAREA(K-1)
                ELSE IF (BUOY(K).GT.0.0D0) THEN
                    PAREA(K)=PAREA(K-1)+BENACCUM(K)-BENACCUM(K-1)
                    NAREA(K) = NAREA(K-1)
                END IF
             END DO
c
c     Determine equilibrium level (EL), which we define as the highest
c     level of non-negative buoyancy above the LCL. Note, this may be
c     the top level if the parcel is still buoyant there.
c
             IF (I3DFLAG.EQ.7) GO TO 102
                DO K = KMAX,KLCL,-1
                   IF (BUOY(K).GE.0.D0) THEN
C  k of equilibrium level
                      KEL = K
                      GO TO 50
                   END IF
                END DO
c
c   If we got through that loop, then there is no non-negative
c   buoyancy above the LCL in the sounding.  In these situations,
c   both CAPE and CIN will be set to -0.1 J/kg. (See below about
c   missing values in V6.1.0). Also, where CAPE is
c   non-zero, CAPE and CIN will be set to a minimum of +0.1 J/kg, so
c   that the zero contour in either the CIN or CAPE fields will
c   circumscribe regions of non-zero CAPE.
c
c   In V6.1.0 of NCL, we added a _FillValue attribute to the return
c   value of this function. At that time we decided to change -0.1 
c   to a more appropriate missing value, which is passed into this 
c   routine as CMSG.
c
c               CAPEOUT = -0.1D0
c               CINOUT = -0.1D0
c   set missing values to zero instead of -0.1
                CMSG = 0.0D0
                CAPEOUT = CMSG
                CINOUT  = CMSG
                KLFC = KMAX
c
                GO TO 102
c
   50           CONTINUE
c
c   If there is an equilibrium level, then CAPE is positive.  We'll
c   define the level of free convection (LFC) as the point below the
c   EL, but at or above the LCL, where accumulated buoyant energy is a
c   minimum.  The net positive area (accumulated buoyant energy) from
c   the LFC up to the EL will be defined as the CAPE, and the net
c   negative area (negative of accumulated buoyant energy) from the
c   parcel starting point to the LFC will be defined as the convective
c   inhibition (CIN).
c
c   First get the LFC according to the above definition.
c
                BENAMIN = 9D9
                KLFC = KMAX
                DO K = KLCL,KEL 
                   IF (BENACCUM(K).LE.BENAMIN) THEN
                      BENAMIN = BENACCUM(K)
                      KLFC = K
                   END IF
                END DO

c
c   Now we can assign values to cape and cin
c
                CAPEOUT = MAX(PAREA(KEL),0.0D0)
                CINOUT = MAX(ABS(NAREA(KEL)),0.0D0)
                IF (CAPEOUT.EQ.0.0D0) CINOUT = 0.0D0
c
c   In V6.1.0 of NCL, we added a _FillValue attribute to the return
c   value of this function. At that time we decided to change -0.1 
c   to a more appropriate missing value, which is passed into this 
c   routine as CMSG.
c
  102           CONTINUE
c
      END DO
c
C  meters AGL
      LCLOUT = (ZREL(KLCL)+(GHTPARI))-TER(I,J)
C  meters AGL
      IF (I3DFLAG.EQ.7) THEN
         CINOUT = 0.D0
         LCLOUT = 0.D0
         LFCOUT = 0.D0
         ELOUT  = 0.D0             
      ELSE
          IF (CAPEOUT.GT.0.D0) THEN

             LFCOUT = (ZREL(KLFC)+(GHTPARI)) - TER(I,J)
             ELOUT = (ZREL(KEL)+(GHTPARI)) - TER(I,J)
             LCLTOUT = TLCL-273.15D0
             ELTOUT = PTMP(KEL)-273.15D0
          ELSE
             LFCOUT = -9999.D0
             ELOUT = 0.D0
             LCLTOUT = TLCL-273.15D0
             ELTOUT = SFTMK(T,I,J)-273.15D0 
          END IF
      END IF

      IF (LCLOUT.LT.0.D0) LCLOUT = 0.D0
      IF (LFCOUT.LT.0.D0) LFCOUT = 0.D0
      IF (ELOUT.LT.0.D0) ELOUT = 0.D0
c
      RETURN
      END
c  

c-------------------------------------------------------------------
c  SUBROUTINE DCAPECALC3D(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,SFQVP,I3DFLAG,
c     +                       TER_FOLLOW,PSAFILE,CAPE,CIN,MIY,MJX,MKZH)
c
c INPUT:
c---------
c PRS(MT,MKZH,MJX,MIY): Pressure levels (hPa)
c TMK(MT,MKZH,MJX,MIY): Temperature on levels (K)
c QVP(MT,MKZH,MJX,MIY): Mixing ratio (kg/kg)
c GHT(MT,MKZH,MJX,MIY): Geopotential height (m)
c      TER(MJX,MIY): Terrain height (m)
c      SFP(MT,MJX,MIY): Surface pressure (hPa)
c    SFTMK(MT,MJX,MIY): Near-surface temperature (e.g., 2m) (K)
c    SFQVP(MT,MJX,MIY): Near-surface mixing ratio (e.g., 2m) (kg/kg)
c           I3DFLAG: 0:MUcape,1:sfc cape,2:MLcape (raise from sfc)
c                    3: MLCAPE (raise mid layer),4:0-3 km sbcape
c                    5: 0-3 km MLCAPE, 6: MUCAPE 0 to -20C
c                    7: Downdraft CAPE
c        TER_FOLLOW: 0: pressure level data, 1: terrain following data
c     
c
c OUTPUT:
c---------
c
c     CAPE(MT,MJX,MIY): CAPE (J/kg)
c      CIN(MT,MJX,MIY): CIN  (J/kg)
c      LCL(MT,MJX,MIY): LCL height (m)
c      LFC(MT,MJX,MIY): LFC height (m)
c
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c NOTE: This routine does not handle missing values (they will be 
c       passed in as if they were real values).
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

c !INTERFACE:
c ------------------------------------------------------------------
C NCLFORTSTART
c
      SUBROUTINE DCAPECALC3D(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,SFQVP,
     +     I3DFLAG,TER_FOLLOW,PSAFILE,CAPE,CIN,LCL,LFC,EL,PGHT,
     +     LCLT,ELT,MIY,MJX,MKZH,MT)
c
      IMPLICIT NONE
      INTEGER MIY,MJX,MKZH,MT,I3DFLAG,TER_FOLLOW
      DOUBLE PRECISION PRS(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TMK(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION QVP(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION GHT(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TER(MIY,MJX)
      DOUBLE PRECISION SFP(MT,MIY,MJX)
      DOUBLE PRECISION SFTMK(MT,MIY,MJX)
      DOUBLE PRECISION SFQVP(MT,MIY,MJX)
      DOUBLE PRECISION CAPE(MT,MIY,MJX)
      DOUBLE PRECISION CIN(MT,MIY,MJX)
      DOUBLE PRECISION LCL(MT,MIY,MJX)
      DOUBLE PRECISION LFC(MT,MIY,MJX)
      DOUBLE PRECISION EL(MT,MIY,MJX)
      DOUBLE PRECISION LCLT(MT,MIY,MJX)
      DOUBLE PRECISION ELT(MT,MIY,MJX)
      DOUBLE PRECISION PGHT(MT,MIY,MJX)
      CHARACTER*(*) PSAFILE
C NCLEND
c Local variables
      INTEGER I,J,T
      INTEGER KPAR1,KPAR2
      DOUBLE PRECISION CAPEOUT,CINOUT,LCLOUT,LFCOUT,ELOUT
      DOUBLE PRECISION PGHTOUT,LCLTOUT,ELTOUT
      INTEGER KLCLOUT,KLFCOUT,KELOUT
      DOUBLE PRECISION QVPPARI,TMKPARI,PRSPARI,GHTPARI

      DOUBLE PRECISION PSADITHTE(150),PSADIPRS(150),PSADITMK(150,150)
      DOUBLE PRECISION PRSF(MKZH,MIY,MJX)
c
c  Calculated the pressure at full sigma levels (a set of pressure
c  levels that bound the layers represented by the vertical grid points)
      CALL DPFCALC(PRS,SFP,PRSF,MIY,MJX,MKZH,TER_FOLLOW)
c
c  Before looping, set lookup table for getting temperature on
c  a pseudoadiabat.
c
      CALL DLOOKUP_TABLE(PSADITHTE,PSADIPRS,PSADITMK,PSAFILE)
c
      DO J = 1,MJX
         DO I = 1,MIY
            DO T = 1,MT
c initialize cape/cin values
              CAPE(T,I,J) = 0.D0
              CIN(T,I,J) = 0.D0
              PGHT(T,I,J) = 0.D0

              CALL SELECTPARCEL(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,SFQVP,
     +                          I3DFLAG,T,I,J,MIY,MJX,MKZH,MT,KPAR1,
     +                          KPAR2,QVPPARI,TMKPARI,PRSPARI,GHTPARI)


              CALL PARCELCAPE(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,I3DFLAG,
     +     T,I,J,MIY,MJX,MKZH,MT,KPAR1,KPAR2,QVPPARI,TMKPARI,PRSPARI,
     +     GHTPARI,PSADITHTE,PSADIPRS,PSADITMK,CAPEOUT,CINOUT,LCLOUT,
     +     LFCOUT,ELOUT,PGHTOUT,LCLTOUT,ELTOUT,KLCLOUT,KLFCOUT,KELOUT)

              CAPE(T,I,J)=CAPEOUT
              CIN(T,I,J)=CINOUT
              LCL(T,I,J)=LCLOUT
              LFC(T,I,J)=LFCOUT
              EL(T,I,J)=ELOUT
              PGHT(T,I,J)=PGHTOUT
              LCLT(T,I,J)=LCLTOUT
              ELT(T,I,J)=ELTOUT
c
            END DO          
         END DO
      END DO
c
      RETURN
      END
	  
c-------------------------------------------------------------------
c     SUBROUTINE EFFECTIVELAYER3D(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,
c    +     SFQVP,PSAFILE,EFFBOTP,EFFTOPP,EFFBOTZ,EFFTOPZ,
c    +     MIY,MJX,MKZH,MT)
c
c INPUT:
c---------
c PRS(MT,MKZH,MJX,MIY): Pressure levels (hPa)
c TMK(MT,MKZH,MJX,MIY): Temperature on levels (K)
c QVP(MT,MKZH,MJX,MIY): Mixing ratio (kg/kg)
c GHT(MT,MKZH,MJX,MIY): Geopotential height (m)
c      TER(MJX,MIY): Terrain height (m)
c      SFP(MT,MJX,MIY): Surface pressure (hPa)
c    SFTMK(MT,MJX,MIY): Near-surface temperature (e.g., 2m) (K)
c    SFQVP(MT,MJX,MIY): Near-surface mixing ratio (e.g., 2m) (kg/kg)
c     
c
c OUTPUT:
c---------
c
c     EFFBOTP(MT,MJX,MIY): Effective Layer Bottom (Pa)
c     EFFTOPP(MT,MJX,MIY): Effective Layer Top (Pa)
c     EFFBOTZ(MT,MJX,MIY): Effective Layer Bottom (m)
c     EFFTOPZ(MT,MJX,MIY): Effective Layer Top (m)
c
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c NOTE: This routine does not handle missing values (they will be 
c       passed in as if they were real values).
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

c !INTERFACE:
c ------------------------------------------------------------------
C NCLFORTSTART
c
      SUBROUTINE EFFECTIVELAYER3D(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,
     +     SFQVP,PSAFILE,EFFBOTP,EFFTOPP,EFFBOTZ,EFFTOPZ,
     +     MIY,MJX,MKZH,MT)
      IMPLICIT NONE
      INTEGER MIY,MJX,MKZH,MT
      DOUBLE PRECISION PRS(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TMK(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION QVP(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION GHT(MKZH,MT,MIY,MJX)
      DOUBLE PRECISION TER(MIY,MJX)
      DOUBLE PRECISION SFP(MT,MIY,MJX)
      DOUBLE PRECISION SFTMK(MT,MIY,MJX)
      DOUBLE PRECISION SFQVP(MT,MIY,MJX)
      DOUBLE PRECISION EFFBOTP(MT,MIY,MJX)
      DOUBLE PRECISION EFFTOPP(MT,MIY,MJX)
      DOUBLE PRECISION EFFBOTZ(MT,MIY,MJX)
      DOUBLE PRECISION EFFTOPZ(MT,MIY,MJX)
      CHARACTER*(*) PSAFILE
C NCLEND
c Local variables
      intent(out) EFFBOTP,EFFTOPP,EFFBOTZ,EFFTOPZ
      INTEGER I,J,T,K,KPAR1,KPAR2,I3DFLAG
      INTEGER KLCLOUT,KLFCOUT,KELOUT
      INTEGER LAYERSTART,LAYERDONE
      DOUBLE PRECISION CAPEOUT,CINOUT,LCLOUT,LFCOUT,ELOUT
      DOUBLE PRECISION PGHTOUT,LCLTOUT,ELTOUT
      DOUBLE PRECISION QVPPARI,TMKPARI,PRSPARI,GHTPARI
      DOUBLE PRECISION PSADITHTE(150),PSADIPRS(150)
      DOUBLE PRECISION PSADITMK(150,150)
      DOUBLE PRECISION CAPETHRESH,CINTHRESH

      CAPETHRESH = 100.D0
      CINTHRESH = 250.D0
c	  We use the surface CAPE for this calculation
      I3DFLAG = 0

c     Load the pseudoadiabat lookup table once for the full domain.
      CALL DLOOKUP_TABLE(PSADITHTE,PSADIPRS,PSADITMK,PSAFILE)

      DO J = 1,MJX
         DO I = 1,MIY
            DO T = 1,MT
               EFFBOTP(T,I,J) = -9999.D0
               EFFTOPP(T,I,J) = -9999.D0
               EFFBOTZ(T,I,J) = -9999.D0
               EFFTOPZ(T,I,J) = -9999.D0
               LAYERSTART = 0
               LAYERDONE = 0

c              First candidate is the near-surface parcel.
               IF ((SFP(T,I,J).GT.0.D0).AND.
     +             (SFTMK(T,I,J).GT.150.D0).AND.
     +             (SFTMK(T,I,J).LT.350.D0).AND.
     +             (SFQVP(T,I,J).GE.0.D0)) THEN
                  KPAR1 = MKZH
                  KPAR2 = MKZH
                  QVPPARI = SFQVP(T,I,J)
                  TMKPARI = SFTMK(T,I,J)
                  PRSPARI = SFP(T,I,J)
                  GHTPARI = TER(I,J)

                  CALL PARCELCAPE(PRS,TMK,QVP,GHT,TER,SFP,SFTMK,
     +                 I3DFLAG,T,I,J,MIY,MJX,MKZH,MT,KPAR1,KPAR2,
     +                 QVPPARI,TMKPARI,PRSPARI,GHTPARI,PSADITHTE,
     +                 PSADIPRS,PSADITMK,CAPEOUT,CINOUT,LCLOUT,
     +                 LFCOUT,ELOUT,PGHTOUT,LCLTOUT,ELTOUT,
     +                 KLCLOUT,KLFCOUT,KELOUT)

                  IF ((CAPEOUT.GE.CAPETHRESH).AND.
     +                (CINOUT.LE.CINTHRESH)) THEN
                     LAYERSTART = 1
                     EFFBOTP(T,I,J) = SFP(T,I,J)
                     EFFBOTZ(T,I,J) = 0.D0
                     EFFTOPP(T,I,J) = SFP(T,I,J)
                     EFFTOPZ(T,I,J) = 0.D0
                  END IF
               END IF

c              Model levels are stored top-down: MKZH is lowest.
c              Skip below-ground or levels that will be invalid
               DO K = MKZH,1,-1
                  IF (LAYERDONE.EQ.0) THEN
                     IF ((PRS(K,T,I,J).GT.0.D0).AND.
     +                   (PRS(K,T,I,J).LE.SFP(T,I,J)).AND.
     +                   (TMK(K,T,I,J).GT.150.D0).AND.
     +                   (TMK(K,T,I,J).LT.350.D0).AND.
     +                   (QVP(K,T,I,J).GE.0.D0).AND.
     +                   (GHT(K,T,I,J).GE.TER(I,J))) THEN
                        KPAR1 = K
                        KPAR2 = K
                        QVPPARI = QVP(K,T,I,J)
                        TMKPARI = TMK(K,T,I,J)
                        PRSPARI = PRS(K,T,I,J)
                        GHTPARI = GHT(K,T,I,J)

                        CALL PARCELCAPE(PRS,TMK,QVP,GHT,TER,SFP,
     +                       SFTMK,I3DFLAG,T,I,J,MIY,MJX,MKZH,MT,
     +                       KPAR1,KPAR2,QVPPARI,TMKPARI,PRSPARI,
     +                       GHTPARI,PSADITHTE,PSADIPRS,PSADITMK,
     +                       CAPEOUT,CINOUT,LCLOUT,LFCOUT,ELOUT,
     +                       PGHTOUT,LCLTOUT,ELTOUT,KLCLOUT,
     +                       KLFCOUT,KELOUT)

                        IF ((CAPEOUT.GE.CAPETHRESH).AND.
     +                      (CINOUT.LE.CINTHRESH)) THEN
                           IF (LAYERSTART.EQ.0) THEN
                              LAYERSTART = 1
                              EFFBOTP(T,I,J) = PRS(K,T,I,J)
                              EFFBOTZ(T,I,J) = GHT(K,T,I,J)-TER(I,J)
                           END IF
                           EFFTOPP(T,I,J) = PRS(K,T,I,J)
                           EFFTOPZ(T,I,J) = GHT(K,T,I,J)-TER(I,J)
                        ELSE IF (LAYERSTART.EQ.1) THEN
c                          First failure above the layer ends the layer.
                           LAYERDONE = 1
                        END IF
                     END IF
                  END IF
               END DO
            END DO
         END DO
      END DO

      RETURN
      END	  
	  
c                                                                     c
c*********************************************************************c
c                                                                     c
C NCLFORTSTART
      DOUBLE PRECISION FUNCTION TONPSADIABAT(THTE,PRS,PSADITHTE,
     &                                       PSADIPRS,PSADITMK,GAMMA)
      IMPLICIT NONE
      DOUBLE PRECISION THTE
      DOUBLE PRECISION PRS
      DOUBLE PRECISION PSADITHTE
      DOUBLE PRECISION PSADIPRS
      DOUBLE PRECISION PSADITMK
      DOUBLE PRECISION GAMMA
C NCLEND
      DOUBLE PRECISION FRACJT
      DOUBLE PRECISION FRACJT2
      DOUBLE PRECISION FRACIP
      DOUBLE PRECISION FRACIP2
      DIMENSION PSADITHTE(150),PSADIPRS(150),PSADITMK(150,150)
      INTEGER IP, IPCH, JT, JTCH
c                                                                     c
c   This function gives the temperature (in K) on a moist adiabat
c   (specified by thte in K) given pressure in hPa.  It uses a
c   lookup table, with data that was generated by the Bolton (1980)
c   formula for theta_e.
c
c     First check if pressure is less than min pressure in lookup table.
c     If it is, assume parcel is so dry that the given theta-e value can
c     be interpretted as theta, and get temperature from the simple dry
c     theta formula.
c
      IF (PRS.LE.PSADIPRS(150)) THEN
          TONPSADIABAT = THTE* (PRS/1000.D0)**GAMMA
          RETURN
      END IF
c
c   Otherwise, look for the given thte/prs point in the lookup table.
c
      DO JTCH = 1,150 - 1
          IF (THTE.GE.PSADITHTE(JTCH) .AND.
     +        THTE.LT.PSADITHTE(JTCH+1)) THEN
              JT = JTCH
              GO TO 213
          END IF
      END DO
      JT = -1
  213 CONTINUE
      DO IPCH = 1,150 - 1
          IF (PRS.LE.PSADIPRS(IPCH) .AND. PRS.GT.PSADIPRS(IPCH+1)) THEN
              IP = IPCH
              GO TO 215
          END IF
      END DO
      IP = -1
  215 CONTINUE
c      IF (JT.EQ.-1 .OR. IP.EQ.-1) THEN
c         print *,'capecalc3d: ',
c     +           'Outside of lookup table bounds. prs,thte=',
c     +      PRS,THTE
c          STOP
c      END IF
      FRACJT = (THTE-PSADITHTE(JT))/ (PSADITHTE(JT+1)-PSADITHTE(JT))
      FRACJT2 = 1.D0 - FRACJT
      FRACIP = (PSADIPRS(IP)-PRS)/ (PSADIPRS(IP)-PSADIPRS(IP+1))
      FRACIP2 = 1.D0 - FRACIP
      IF (PSADITMK(IP,JT).GT.1D9 .OR. PSADITMK(IP+1,JT).GT.1D9 .OR.
     +    PSADITMK(IP,JT+1).GT.1D9 .OR. PSADITMK(IP+1,JT+1).GT.1D9) THEN
          print *,'capecalc3d: ',
     +      'Tried to access missing temperature in lookup table.',
     +      'Prs and Thte probably unreasonable. prs,thte=',PRS,THTE
          STOP
      END IF
      TONPSADIABAT = FRACIP2*FRACJT2*PSADITMK(IP,JT) +
     +               FRACIP*FRACJT2*PSADITMK(IP+1,JT) +
     +               FRACIP2*FRACJT*PSADITMK(IP,JT+1) +
     +               FRACIP*FRACJT*PSADITMK(IP+1,JT+1)
c
      RETURN
      END
c                                                                     c
c*********************************************************************c
      SUBROUTINE DLOOKUP_TABLE(PSADITHTE,PSADIPRS,PSADITMK,FNAME)
      DOUBLE PRECISION PSADITHTE
      DOUBLE PRECISION PSADIPRS
      DOUBLE PRECISION PSADITMK
c   Set up lookup table for getting temperature on a pseudoadiabat.
      CHARACTER*(*) FNAME
      DIMENSION PSADITHTE(150),PSADIPRS(150),PSADITMK(150,150)

c      FNAME ='psadilookup.dat'
      IUSTNLIST = 33
      OPEN (UNIT=IUSTNLIST,FILE=FNAME,FORM='formatted',STATUS='old')
      DO I = 1,14
          READ (IUSTNLIST,FMT=*)
      END DO
      READ (IUSTNLIST,FMT=*) NTHTE,NPRS
      IF (NTHTE.NE.150 .OR. NPRS.NE.150) THEN
          WRITE (IUP,FMT=*)
     +      'Number of pressure or theta_e levels in lookup table'
          WRITE (IUP,FMT=*) 'file not = 150.  Check lookup table file.'
          STOP
      END IF
      READ (IUSTNLIST,FMT=173) (PSADITHTE(JT),JT=1,NTHTE)
      READ (IUSTNLIST,FMT=173) (PSADIPRS(IP),IP=1,NPRS)
      READ (IUSTNLIST,FMT=173) ((PSADITMK(IP,JT),IP=1,NPRS),JT=1,NTHTE)
  173 FORMAT (5D15.7)
      CLOSE (IUSTNLIST)

      RETURN
      END
c                                                                     c
c*********************************************************************c
c                                                                     c
      SUBROUTINE DPFCALC(PRS,SFP,PF,MIY,MJX,MKZH,TER_FOLLOW)
      DOUBLE PRECISION PRS
      DOUBLE PRECISION SFP
      DOUBLE PRECISION PF
c
c     Historically, this routine calculated the pressure at full sigma
c     levels when RIP was specifically designed for MM4/MM5 output.
c     With the new generalized RIP (Feb '02), this routine is still
c     intended to calculate a set of pressure levels that bound the
c     layers represented by the vertical grid points, although no such
c     layer boundaries are assumed to be defined.  The routine simply
c     uses the midpoint between the pressures of the vertical grid
c     points as the bounding levels.  The array only contains mkzh
c     levels, so the pressure of the top of the uppermost layer is
c     actually excluded.  The kth value of pf is the lower bounding
c     pressure for the layer represented by kth data level.  At the
c     lower bounding level of the lowest model layer, it uses the
c     surface pressure, unless the data set is pressure-level data, in
c     which case it assumes the lower bounding pressure level is as far
c     below the lowest vertical level as the upper bounding pressure
c     level is above.
c
      INTEGER MIY,MJX,MKZH
      DIMENSION PRS(MKZH,MIY,MJX),SFP(MIY,MJX),PF(MKZH,MIY,MJX)
      INTEGER TER_FOLLOW

c      print *,MKZH,MIY,MJX
c
C  do j=1,mjx-1  Artifact of MM5
      DO J = 1,MJX
C  do i=1,miy-1  staggered grid
          DO I = 1,MIY
              DO K = 1,MKZH

                  IF (K.EQ.MKZH) THEN
C  terrain-following data
                      IF (TER_FOLLOW.EQ.1) THEN
                          PF(K,I,J) = SFP(I,J)
C  pressure-level data
                      ELSE
                          PF(K,I,J) = SFP(I,J)
c                          PF(K,I,J) = .5D0* (3.D0*PRS(K,I,J)-
c     +                                PRS(K-1,I,J))
                      END IF
                  ELSE
                      PF(K,I,J) = .5D0* (PRS(K+1,I,J)+PRS(K,I,J))
                  END IF
              END DO
          END DO
      END DO
c
      RETURN
      END
c======================================================================
c
c !IROUTINE: VIRTUAL -- Calculate virtual temperature (K)
c
c !DESCRIPTION:
c
c   This function returns a single value of virtual temperature in
c   K, given temperature in K and mixing ratio in kg/kg.  For an
c   array of virtual temperatures, use subroutine VIRTUAL_TEMP.
c
c !INPUT:
c    RATMIX - water vapor mixing ratio (kg/kg)
c    TEMP   - temperature (K)
c
c !OUTPUT:
c    TV     - Virtual temperature (K)
c
c !ASSUMPTIONS:
c
c !REVISION HISTORY:
c     2009-March  - Mark T. Stoelinga - from RIP4.5
c     2010-August - J. Schramm - modified to run with NCL and ARW wrf output
c
c ------------------------------------------------------------------
      DOUBLE PRECISION FUNCTION VIRTUAL(TEMP,RATMIX)
      IMPLICIT NONE
      DOUBLE PRECISION TEMP,RATMIX
      DOUBLE PRECISION EPS
      EPS = 0.622D0
      VIRTUAL = TEMP* (EPS+RATMIX)/ (EPS* (1.D0+RATMIX))
      RETURN
      END

c======================================================================
c !IROUTINE: WETBULB -- Calculate wet bulb temperature (K)
c
c !DESCRIPTION:
c
c This function returns the approximate wetbulb temperature given
c  thhe temperature, pressure, and specific humidity of water vapor.
c
c !INPUT:
c  TEMP    - Temperature (K)
c  PRES    - Pressure (hPa)
c  QV      - Specific Humidity - Vapor (kg/kg)
c 
c !OUTPUT:
c  TW      - Wet-bulb Temperature (K)
c======================================================================
      DOUBLE PRECISION FUNCTION WETBULB(TEMP,PRES,QV)

      IMPLICIT NONE

      DOUBLE PRECISION TEMP,PRES,QV
      DOUBLE PRECISION E,TDC,TC,TWBC
      DOUBLE PRECISION EPS

      EPS = 0.622D0
c      E = QV*PRES/(EPS+QV)
      E = (QV*(PRES*100D0))/EPS
c----------------------------------------------------------------
c Dewpoint from Bolton (1980)
c TDC returned in Celsius
c----------------------------------------------------------------
      TDC = (243.5D0*LOG(MAX(E,0.001D0)/6.112D0))
     +     /(17.67D0-LOG(MAX(E,0.001D0)/6.112D0))
      TC = TEMP - 273.15D0

c----------------------------------------------------------------
c Stull (2011) wet bulb approximation
c Accurate to ~1C
c----------------------------------------------------------------
      TWBC = TC*
     +       ATAN(0.151977D0*
     +       SQRT(TDC+8.313659D0))
     +       +ATAN(TC+TDC)
     +       -ATAN(TDC-1.676331D0)
     +       +0.00391838D0*
     +       TDC*SQRT(TDC)*
     +       ATAN(0.023101D0*TDC)
     +       -4.686035D0

      WETBULB = TWBC + 273.15D0

      RETURN
      END
