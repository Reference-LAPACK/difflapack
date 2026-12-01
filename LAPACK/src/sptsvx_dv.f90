!  SPTSVX_DV: Vector forward after SPTSVX (factor in DF, EF; solution in X; see SPTSVX_D).
!
!  =====================================================================
SUBROUTINE SPTSVX_DV(FACT, N, NRHS, D, DD, E, DE, DF, EF, B, LDB, X, LDX, RCOND, FERR, BERR, BD, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT
  INTEGER, INTENT(IN) :: N, NRHS, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(INOUT) :: D(*), E(*), DF(*), EF(*), B(LDB, *), X(LDX, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(IN) :: DD(NDIR, N), DE(NDIR, MAX(1, N - 1))
  REAL, INTENT(INOUT) :: FERR(*), BERR(*)
  REAL, INTENT(OUT) :: RCOND
  REAL, INTENT(INOUT) :: BD(NDIR, LDB, NRHS)

  INTEGER :: IDIR, I, IR, INFO_RS
  REAL :: WORK(MAX(1, 2*N)), BTMP(LDB, NRHS)

  EXTERNAL :: SPTSVX, SPTTRS

  INFO = 0
  CALL SPTSVX(FACT, N, NRHS, D, E, DF, EF, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, INFO)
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
          IF (I < N) BTMP(I, IR) = BTMP(I, IR) - DE(IDIR, I)*X(I + 1, IR)
        END IF
      END DO
    END DO
    CALL SPTTRS(N, NRHS, DF, EF, BTMP, LDB, INFO_RS)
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
END SUBROUTINE SPTSVX_DV
