      SUBROUTINE SHIFTE(NKOOR,NKOEF,CO,IP,REF,SC)
      IMPLICIT REAL*8 (A-H,O-Z)
      CHARACTER*8 ZC,BEFEHL1,BEFEHL2
      PARAMETER (NPU=5000,NC=500,NKO=10)
      DIMENSION REF(NKOOR),REFAU(NKOOR),SC(NKOOR),DEL(NKOOR)
      DIMENSION AUMIN(NKOOR), SIMIN(NKOOR)
      CHARACTER(LEN=80) REFAUString
      CHARACTER(LEN=80) REFSIString
      CHARACTER(LEN=80) AUString
      CHARACTER(LEN=80) SIString
      CHARACTER(LEN=80) SHIFTString
      CHARACTER(LEN=80) DELString
      CHARACTER(LEN=80) IOString,IOString2
      COMMON/FAK/FA(30)
!     COMMON/COEF1/DRU
!     COMMON/COEF/ CO(NC),IP(NC,NKO)
      DIMENSION CO(NKOEF),IP(NKOEF,NKOOR)
      DIMENSION IND(500,2),IZ(2),IHI(10),SHIFT(10)
      DIMENSION COH(NKOEF),NN(10)
      DATA BEFEHL1/'MIN     '/
      DATA BEFEHL2/'SHIFT   '/
      DATA NWORK,NKOMAX/500,10/
      DATA FACTE/2.1947463d5/
      write(REFAUString,'(A15)') 'REF IN A.U.'
      write(REFSIString,'(A14)') 'REF IN ANG'
      write(AUString,'(A15)') 'MINIMUM IN A.U.'
      write(SIString,'(A14)') 'MINIMUM IN ANG'
      write(SHIFTString,'(A13)') 'SHIFT IN A.U.'
      write(DELString,'(A12)') 'SHIFT IN ANG'
      CALL MAFAK
      dru=2
      eps=8.d0
      itmax=10
      h=3.d0
 1000 FORMAT(8F10.5)
      ITMAX=ZIT+0.1
      IF(ITMAX.EQ.0) ITMAX=80
      IF(EPS.EQ.0.D0) EPS=10
      EPS=10**(-EPS)
      IF(H.EQ.0.D0) H=5
      H=10**(-H)
!     WRITE(6,'(1x,A,F10.1,2D10.3,I10)') "DRU,EPS,H,ZIT",
!    & DRU,EPS,H,ITMAX
!     IF(NKOEF.GT.NWORK) CALL ERROR(1)
!     IF(NKOOR.GT.NKOMAX) CALL ERROR(2)
!     READ(5,1005,END=600) ZC,SHIFT
 1005 FORMAT(A8,2X,7F10.5)
      shift=0.d0
!     IF(ZC.EQ.BEFEHL1) THEN
      call minimize(nkoor,shift,nkoef,co,ip)
      DO 87 I=1,NKOOR
      DEL(I)=SHIFT(I)/SC(I)
      AUMIN(I)=SHIFT(I)+REFAU(I)
   87 SIMIN(I)=SHIFT(I)/SC(I)+REF(I)
      WRITE(6,2005)
!     write(6,2100) adjustl(REFAUString),(REFAU(I),I=1,NKOOR)
      write(6,2100) adjustl(REFAUString),(REF(I),I=1,NKOOR)
      WRITE(6,2100) SHIFTString,(SHIFT(I),I=1,NKOOR)
!     WRITE(6,2100) DELString,(DEL(I),I=1,NKOOR)
      write(6,2099) AUString,(AUMIN(I),I=1,NKOOR)
!     write(6,2100) SIString,(SIMIN(I),I=1,NKOOR)
!     write(11,2101) (SIMIN(I),I=1,NKOOR)
      DO 5 I=1,NKOEF
    5 COH(I)=CO(I)
      CALL IVAL(IND,IP,NWORK,NKOOR,NKOEF)
      NKOR=NKOEF
      DO 60 I=1,NKOEF
      DO 11 J=1,NKOOR
   11 NN(J)=IP(I,J)
      L1=-1
   71 L1=L1+1
      IF(L1.GT.NN(1)) GOTO 60
      IF(NKOOR.EQ.1) GOTO 61
      L2=-1
   72 L2=L2+1
      IF(L2.GT.NN(2)) GOTO 71
      IF(NKOOR.EQ.2) GOTO 62
      L3=-1
   73 L3=L3+1
      IF(L3.GT.NN(3)) GOTO 72
      IF(NKOOR.EQ.3) GOTO 63
      L4=-1
   74 L4=L4+1
      IF(L4.GT.NN(4)) GOTO 73
      IF(NKOOR.EQ.4) GOTO 64
      L5=-1
   75 L5=L5+1
      IF(L5.GT.NN(5)) GOTO 74
      IF(NKOOR.EQ.5) GOTO 65
      L6=-1
   76 L6=L6+1
      IF(L6.GT.NN(6)) GOTO 75
      IF(NKOOR.EQ.6) GOTO 66
      L7=-1
   77 L7=L7+1
      IF(L7.GT.NN(7)) GOTO 76
      IF(NKOOR.EQ.7) GOTO 67
      L8=-1
   78 L8=L8+1
      IF(L8.GT.NN(8)) GOTO 77
      IF(NKOOR.EQ.8) GOTO 68
      L9=-1
   79 L9=L9+1
      IF(L9.GT.NN(9)) GOTO 78
      IF(NKOOR.EQ.9) GOTO 69
      L10=-1
   80 L10=L10+1
      IF(L10.GT.NN(10)) GOTO 79
      IHI(10)=L10
   69 IHI(9)=L9
   68 IHI(8)=L8
   67 IHI(7)=L7
   66 IHI(6)=L6
   65 IHI(5)=L5
   64 IHI(4)=L4
   63 IHI(3)=L3
   62 IHI(2)=L2
   61 IHI(1)=L1
      PR=1.D0
      DO 17 KK=1,NKOOR
      IF(IHI(KK).EQ.0) GOTO 17
      PR=PR*BINOM(NN(KK),IHI(KK))*SHIFT(KK)**IHI(KK)
   17 IHI(KK)=IP(I,KK)-IHI(KK)
      CALL JVAL(IZ,IHI)
      IF(IZ(1).EQ.IND(I,1).AND.IZ(2).EQ.IND(I,2)) GOTO 14
      Z=COH(I)*PR
      DO 12 KK=1,NKOR
   12 IF(IZ(1).EQ.IND(KK,1).AND.IZ(2).EQ.IND(KK,2)) GOTO 13
      NKOR=NKOR+1
      IF(NKOR.GT.NWORK) stop
      KK=NKOR
      IND(KK,1)=IZ(1)
      IND(KK,2)=IZ(2)
      CO(KK)=0
   13 CO(KK)=CO(KK)+Z
   14 GOTO (71,72,73,74,75,76,77,78,79,80) NKOOR
   60 CONTINUE
      IF(NKOR.EQ.NKOEF) GOTO 50
      KK=NKOEF+1
      DO 51 I=KK,NKOR
      CALL HILF(IND(I,1),IND(I,2),IHI,NKOOR)
      DO 51 J=1,NKOOR
   51 IP(I,J)=IHI(J)
      NKOEF=NKOR
   50 DO 20 I=1,NKOEF
      SU=0
      DO J=1,NKOOR
        SU=SU+IP(I,J)
      ENDDO
!     IF(ZC.NE.BEFEHL1) THEN
!       WRITE(11,2006) CO(I),(IP(I,J),J=1,NKOOR)
!     ELSE
        IF(SU.GE.2.d0) THEN
          WRITE(11,2000) CO(I),(IP(I,J),J=1,NKOOR)
        ENDIF
!     ENDIF
   20 CONTINUE
 2006 FORMAT(F13.10,10I2)
 2000 FORMAT(F10.8,10I2)
      ! 
      WRITE(6,2001)
      WRITE(IOString,'(A1,A10,I1,A12,A1)') '(','1x,F14.10,',NKOOR,
     &'I2,F14.10',')'
      DO 21 I=1,NKOEF
   21 WRITE(6,IOString) CO(I),(IP(I,J),J=1,NKOOR),COH(I)
      !
!     WRITE(IOString2,'(A1,A11,I1,A37,A1)') '(',"/1X,'FOR',",NKOOR,
!    &"(F10.6,5X),'CALCULATED VALUE:',F20.10",')'
!     WRITE(IOString,'(A1,A10,I2,A44,A1)') "(","1X,'FOR ',",NKOOR,
!    &     "(F10.6,5X),'CALCULATED VALUE:',2F20.10,F10.2",")"
!     WRITE(IOString2,'(A1,I2,A12,A1)') "(",NKOOR,"F10.6,F20.10",")"
!     IX=0
! 500 READ(5,IOString2,END=600,ERR=600) (SHIFT(I),I=1,NKOOR),EREF
!     IF(IX.EQ.0) THEN
!       IX=1
!       WRITE(6,'(/1x,A)') "CHECK"
!     ENDIF
!     Z=0.d0
!     DO I=1,NKOEF
!       X=CO(I)
!       DO J=1,NKOOR
!         X=X*SHIFT(J)**IP(I,J)
!       ENDDO
!       Z=Z+X
!     ENDDO
!     WRITE(6,IOString) (SHIFT(I),I=1,NKOOR),Z,Z-EREF,(Z-EREF)*FACTE
!     GOTO 500
  600 STOP
 2005 FORMAT(/1X,'CALCULATED MINIMUM:'/)
 2099 format(1x,A15,1x,8F14.8)
 2100 format(1x,A15,1x,8F14.8)
 2101 format(8F10.7)
 2003 FORMAT(1X,6F20.10)
 2004 FORMAT(1X,'FOR ',6(F10.6,5X),'CALCULATED VALUE:',F20.10)
 2001 FORMAT(/1X,'NEW COEFFICIENTS / OLD COEFFICIENTS'/)
 2002 FORMAT(1X,F10.7,6I3,6X,F10.7)
 2205 FORMAT(/1X,'REFERENCE:'/)
      END
      FUNCTION BINOM(N,K)
      IMPLICIT REAL*8 (A-H,O-Z)
      COMMON/FAK/FA(30)
      BINOM=FA(N+1)/(FA(K+1)*FA(N-K+1))
      RETURN
      END
      SUBROUTINE MAFAK
      IMPLICIT REAL*8 (A-H,O-Z)
      COMMON/FAK/FA(30)
      FA(1)=1.D0
      DO 1 I=2,30
      N=I-1
    1 FA(I)=FA(N)*N
      RETURN
      END
      SUBROUTINE IVAL(IND,IP,NWORK,NKOOR,NCO)
      DIMENSION IND(NWORK,2),IP(NCO,NKOOR),IHI(2),IJ(2),IK(2),INDEX(2)
      SAVE IZ,IZMAX,INDEX
      IZ=(NKOOR-1)/5+1
      INDEX(1)=5
      INDEX(IZ)=MOD(NKOOR+IZ-1,6)
      DO 1 I=1,NCO
      IND(I,1)=0
      IND(I,2)=0
      DO 1 J=1,IZ
      DO 1 K=1,INDEX(J)
    1 IND(I,J)=IND(I,J)+IP(I,(J-1)*5+K)*10**((5-K)*2)
      RETURN
      ENTRY JVAL(IJ,IHI)
      IJ(1)=0
      IJ(2)=0
      DO 2 J=1,IZ
      DO 2 K=1,INDEX(J)
    2 IJ(J)=IJ(J)+IHI((J-1)*5+K)*10**((5-K)*2)
      RETURN
      ENTRY HILF(I1,I2,IHI,NKOOR)
      IK(1)=I1
      IK(2)=I2
      DO 3 J=1,IZ
      DO 3 I=1,INDEX(J)
      IFAK=10**((5-I)*2)
      IH=IK(J)/IFAK
      IHI((J-1)*5+I)=IH
    3 IK(J)=IK(J)-IH*IFAK
      RETURN
      END
