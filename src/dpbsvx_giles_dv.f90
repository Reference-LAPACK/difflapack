!  DPBSVX_DV
!
!  =====================================================================
SUBROUTINE DPBSVX_DV(FACT, UPLO, N, KD, NRHS, AB, LDAB, AFB, LDAFB, DAB, EQUED, S, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, IWORK, BD, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT, UPLO
  INTEGER, INTENT(IN) :: N, KD, NRHS, LDAB, LDAFB, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  CHARACTER(1), INTENT(INOUT) :: EQUED
  INTEGER, INTENT(INOUT) :: IWORK(*)
  DOUBLE PRECISION, INTENT(INOUT) :: AB(LDAB, *), AFB(LDAFB, *), B(LDB, *), WORK(*)
  DOUBLE PRECISION, INTENT(IN) :: DAB(ndir, LDAB, N)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(NDIR, LDB, NRHS)
  DOUBLE PRECISION, INTENT(INOUT) :: X(LDX, *), S(*), FERR(*), BERR(*)
  DOUBLE PRECISION, INTENT(OUT) :: RCOND

  INTEGER :: I, J, IR, IDIR, JLO, JHI, JL1, KR, INFO_RS
  LOGICAL :: LOWER
  DOUBLE PRECISION :: BTMP(LDB, NRHS)

  EXTERNAL :: DPBSVX, DPBTRS

  LOWER = UPLO == 'L' .OR. UPLO == 'l'

  CALL DPBSVX(FACT, UPLO, N, KD, NRHS, AB, LDAB, AFB, LDAFB, EQUED, S, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, IWORK, INFO)
  IF (INFO /= 0) RETURN

  DO IDIR = 1, NDIR
    DO IR = 1, NRHS
      DO I = 1, N
        BTMP(I, IR) = bd(IDIR, I, IR)
      END DO
    END DO

    IF (LOWER) THEN
      DO IR = 1, NRHS
        DO I = 1, N
          JL1 = MAX(1, I - KD)
          DO J = JL1, I
            KR = 1 + I - J
            BTMP(I, IR) = BTMP(I, IR) - DAB(IDIR, KR, J) * X(J, IR)
          END DO
          JLO = I + 1
          JHI = MIN(N, I + KD)
          DO J = JLO, JHI
            KR = 1 + J - I
            BTMP(I, IR) = BTMP(I, IR) - DAB(IDIR, KR, I) * X(J, IR)
          END DO
        END DO
      END DO
    ELSE
      DO IR = 1, NRHS
        DO I = 1, N
          JLO = I
          JHI = MIN(N, I + KD)
          DO J = JLO, JHI
            KR = KD + 1 + I - J
            BTMP(I, IR) = BTMP(I, IR) - DAB(IDIR, KR, J) * X(J, IR)
          END DO
          JLO = MAX(1, I - KD)
          JHI = I - 1
          DO J = JLO, JHI
            KR = KD + 1 + J - I
            BTMP(I, IR) = BTMP(I, IR) - DAB(IDIR, KR, I) * X(J, IR)
          END DO
        END DO
      END DO
    END IF

    CALL DPBTRS(UPLO, N, KD, NRHS, AFB, LDAFB, BTMP, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      RETURN
    END IF

    DO IR = 1, NRHS
      DO I = 1, N
        bd(IDIR, I, IR) = BTMP(I, IR)
      END DO
    END DO
  END DO
END SUBROUTINE DPBSVX_DV
