!  ZPTSVX_DV: Vector forward (D real*8, E complex*16 Hermitian; see ZPTSVX_D).
!
!  =====================================================================
SUBROUTINE ZPTSVX_DV(FACT, N, NRHS, D, DD, E, DE, DF, EF, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, BD, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT
  INTEGER, INTENT(IN) :: N, NRHS, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(INOUT) :: D(*), DF(*)
  COMPLEX*16, INTENT(INOUT) :: E(*), EF(*), B(LDB, *), X(LDX, *), WORK(*)
  DOUBLE PRECISION, INTENT(IN) :: DD(NDIR, N)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(IN) :: DE(NDIR, MAX(1, N - 1))
  COMPLEX*16, INTENT(INOUT) :: BD(NDIR, LDB, NRHS)
  DOUBLE PRECISION, INTENT(INOUT) :: FERR(*), BERR(*)
  DOUBLE PRECISION, INTENT(INOUT) :: RWORK(*)
  DOUBLE PRECISION, INTENT(OUT) :: RCOND

  INTEGER :: IDIR, I, IR, INFO_RS
  COMPLEX*16 :: BTMP(LDB, NRHS)

  EXTERNAL :: ZPTSVX, ZPTTRS

  CALL ZPTSVX(FACT, N, NRHS, D, E, DF, EF, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, RWORK, INFO)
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
          IF (I < N) BTMP(I, IR) = BTMP(I, IR) - DCONJG(DE(IDIR, I))*X(I + 1, IR)
        END IF
      END DO
    END DO
    CALL ZPTTRS('L', N, NRHS, DF, EF, BTMP, LDB, INFO_RS)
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
END SUBROUTINE ZPTSVX_DV
