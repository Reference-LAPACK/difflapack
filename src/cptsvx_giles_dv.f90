!  CPTSVX_DV: Vector forward (D real, E complex Hermitian; see CPTSVX_D).
!
!  =====================================================================
SUBROUTINE CPTSVX_DV(FACT, N, NRHS, D, DD, E, DE, DF, EF, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, BD, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT
  INTEGER, INTENT(IN) :: N, NRHS, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(INOUT) :: D(*), DF(*)
  COMPLEX, INTENT(INOUT) :: E(*), EF(*), B(LDB, *), X(LDX, *), WORK(*)
  REAL, INTENT(IN) :: DD(NDIR, N)
  COMPLEX, INTENT(IN) :: DE(MAX(1, N - 1), NDIR)
  COMPLEX, INTENT(INOUT) :: BD(NDIR, LDB, NRHS)
  REAL, INTENT(INOUT) :: FERR(*), BERR(*)
  REAL, INTENT(INOUT) :: RWORK(*)
  REAL, INTENT(OUT) :: RCOND

  INTEGER :: IDIR, I, IR, INFO_RS
  COMPLEX :: BTMP(LDB, NRHS)

  EXTERNAL :: CPTSVX, CPTTRS

  CALL CPTSVX(FACT, N, NRHS, D, E, DF, EF, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, INFO)
  IF (INFO /= 0) RETURN

  DO IDIR = 1, NDIR
    DO IR = 1, NRHS
      DO I = 1, N
        BTMP(I, IR) = BD(IDIR, I, IR)
      END DO
    END DO
    DO IR = 1, NRHS
      DO I = 1, N
        BTMP(I, IR) = BTMP(I, IR) - DD(IDIR, I)*X(I, IR)
        IF (N > 1) THEN
          IF (I > 1) BTMP(I, IR) = BTMP(I, IR) - DE(IDIR, I - 1)*X(I - 1, IR)
          IF (I < N) BTMP(I, IR) = BTMP(I, IR) - CONJG(de(idir, I))*X(I + 1, IR)
        END IF
      END DO
    END DO
    CALL CPTTRS('L', N, NRHS, DF, EF, BTMP, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      RETURN
    END IF
    DO IR = 1, NRHS
      DO I = 1, N
        BD(IDIR, I, IR) = BTMP(I, IR)
      END DO
    END DO
  END DO
END SUBROUTINE CPTSVX_DV
