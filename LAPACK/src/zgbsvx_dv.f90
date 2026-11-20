!  ZGBSVX_DV: One DGBSVX then band matvec + ZGBTRS per direction (solution in X).
!
!  =====================================================================
SUBROUTINE ZGBSVX_DV(FACT, TRANS, N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, DAB, IPIV, EQUED, R, C, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, BD, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT, TRANS
  INTEGER, INTENT(IN) :: N, KL, KU, NRHS, LDAB, LDAFB, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  CHARACTER(1), INTENT(INOUT) :: EQUED
  INTEGER, INTENT(INOUT) :: IPIV(*)
  DOUBLE PRECISION, INTENT(INOUT) :: RWORK(*)
  DOUBLE COMPLEX, INTENT(INOUT) :: AB(LDAB, *), AFB(LDAFB, *), B(LDB, *), WORK(*)
  DOUBLE COMPLEX, INTENT(IN) :: DAB(ndir, LDAB, N)
  DOUBLE COMPLEX, INTENT(INOUT) :: bd(NDIR, LDB, NRHS)
  DOUBLE COMPLEX, INTENT(INOUT) :: X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: R(*), C(*), FERR(*), BERR(*)
  DOUBLE PRECISION, INTENT(OUT) :: RCOND

  INTEGER :: I, J, IR, IDIR, JLO, JHI, ILO, IHI, KD, INFO_RS
  DOUBLE COMPLEX :: BTMP(LDB, NRHS)

  EXTERNAL :: ZGBSVX, ZGBTRS

  CALL ZGBSVX(FACT, TRANS, N, KL, KU, NRHS, AB, LDAB, AFB, LDAFB, IPIV, EQUED, R, C, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, INFO)
  IF (INFO /= 0) RETURN

  DO IDIR = 1, NDIR
    DO IR = 1, NRHS
      DO I = 1, N
        BTMP(I, IR) = bd(IDIR, I, IR)
      END DO
    END DO

    SELECT CASE (TRANS)
    CASE ('N', 'n')
      DO IR = 1, NRHS
        DO I = 1, N
          JLO = MAX(1, I - KL)
          JHI = MIN(N, I + KU)
          DO J = JLO, JHI
            KD = KU + 1 + I - J
            BTMP(I, IR) = BTMP(I, IR) - DAB(IDIR, KD, J) * X(J, IR)
          END DO
        END DO
      END DO
    CASE ('T', 't')
      DO IR = 1, NRHS
        DO J = 1, N
          ILO = MAX(1, J - KU)
          IHI = MIN(N, J + KL)
          DO I = ILO, IHI
            KD = KU + 1 + I - J
            BTMP(J, IR) = BTMP(J, IR) - DAB(IDIR, KD, J) * X(I, IR)
          END DO
        END DO
      END DO
    CASE ('C', 'c')
      DO IR = 1, NRHS
        DO J = 1, N
          ILO = MAX(1, J - KU)
          IHI = MIN(N, J + KL)
          DO I = ILO, IHI
            KD = KU + 1 + I - J
            BTMP(J, IR) = BTMP(J, IR) - CONJG(DAB(IDIR, KD, J)) * X(I, IR)
          END DO
        END DO
      END DO
    CASE DEFAULT
      INFO = -1
      RETURN
    END SELECT

    CALL ZGBTRS(TRANS, N, KL, KU, NRHS, AFB, LDAFB, IPIV, BTMP, LDB, INFO_RS)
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
END SUBROUTINE ZGBSVX_DV
