!  DGBSVX_BV: Transposed band solve on stacked cotangents, then A_bar per direction.
!
!  =====================================================================
SUBROUTINE DGBSVX_BV(TRANS, N, KL, KU, NRHS, AFB, ADB, LDAFB, IPIV, X, BDB, LDX, LDB, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, KL, KU, NRHS, LDAFB, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: AFB(LDAFB, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(NDIR, LDAFB, N)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  CHARACTER(1) :: TS
  INTEGER :: I, J, K, IDIR, ILO, IHI, KD, INFO_RS
  DOUBLE PRECISION :: BTMP(LDB, NRHS)

  EXTERNAL :: DGBTRS

  INFO = 0
  IF (TRANS == 'N' .OR. TRANS == 'n') THEN
    TS = 'T'
  ELSE
    TS = 'N'
  END IF

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL DGBTRS(TS, N, KL, KU, NRHS, AFB, LDAFB, IPIV, BTMP, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      RETURN
    END IF
    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO

  DO IDIR = 1, NDIR
    adb(IDIR, 1:LDAFB, 1:N) = 0.0D0
    DO J = 1, N
      ILO = MAX(1, J - KU)
      IHI = MIN(N, J + KL)
      DO I = ILO, IHI
        KD = KU + 1 + I - J
        DO K = 1, NRHS
          adb(IDIR, KD, J) = adb(IDIR, KD, J) - bdb(IDIR, I, K) * X(J, K)
        END DO
      END DO
    END DO
  END DO
END SUBROUTINE DGBSVX_BV
