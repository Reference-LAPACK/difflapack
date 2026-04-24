!  ZGTSVX_DV
!  =====================================================================
SUBROUTINE ZGTSVX_DV(FACT, TRANS, N, NRHS, DL, D, DU, DLF, DF, DUF, DU2, IPIV, DLDL, DD, DUDU, B, LDB, X, LDX, &
    RCOND, FERR, BERR, WORK, RWORK, BD, NDIR, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: FACT, TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDB, LDX, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(INOUT) :: IPIV(*)
  COMPLEX*16, INTENT(INOUT) :: DL(*), D(*), DU(*), DLF(*), DF(*), DUF(*), DU2(*), B(LDB, *), WORK(*)
  DOUBLE PRECISION, INTENT(INOUT) :: RWORK(*)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(IN) :: DLDL(NDIR, MAX(1, N - 1)), dd(NDIR, N), DUDU(NDIR, MAX(1, N - 1))
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(INOUT) :: bd(NDIR, LDB, NRHS)
  COMPLEX*16, INTENT(INOUT) :: X(LDX, *), FERR(*), BERR(*)
  DOUBLE PRECISION, INTENT(OUT) :: RCOND

  INTEGER :: I, J, IR, IDIR, INFO_RS
  COMPLEX*16 :: btmp(LDB, NRHS)

  EXTERNAL :: ZGTSVX, ZGTTRS

  CALL ZGTSVX(FACT, TRANS, N, NRHS, DL, D, DU, DLF, DF, DUF, DU2, IPIV, B, LDB, X, LDX, RCOND, FERR, BERR, WORK, &
      RWORK, INFO)
  IF (INFO /= 0) RETURN

  DO IDIR = 1, NDIR
    DO IR = 1, NRHS
      DO I = 1, N
        btmp(I, IR) = bd(IDIR, I, IR)
      END DO
    END DO
    SELECT CASE (TRANS)
    CASE ('N', 'n')
      DO IR = 1, NRHS
        DO I = 1, N
          btmp(I, IR) = btmp(I, IR) - dd(IDIR, I) * X(I, IR)
          IF (N > 1) THEN
            IF (I > 1) btmp(I, IR) = btmp(I, IR) - DLDL(IDIR, I - 1) * X(I - 1, IR)
            IF (I < N) btmp(I, IR) = btmp(I, IR) - DUDU(IDIR, I) * X(I + 1, IR)
          END IF
        END DO
      END DO
    CASE ('T', 't')
      IF (N == 1) THEN
        DO IR = 1, NRHS
          btmp(1, IR) = btmp(1, IR) - dd(IDIR, 1) * X(1, IR)
        END DO
      ELSE
        DO IR = 1, NRHS
          btmp(1, IR) = btmp(1, IR) - dd(IDIR, 1) * X(1, IR) - DLDL(IDIR, 1) * X(2, IR)
          DO J = 2, N - 1
            btmp(J, IR) = btmp(J, IR) - DUDU(IDIR, J - 1) * X(J - 1, IR) - dd(IDIR, J) * X(J, IR) - DLDL(IDIR, J) * X(J + 1, IR)
          END DO
          btmp(N, IR) = btmp(N, IR) - DUDU(IDIR, N - 1) * X(N - 1, IR) - dd(IDIR, N) * X(N, IR)
        END DO
      END IF
    CASE ('C', 'c')
      IF (N == 1) THEN
        DO IR = 1, NRHS
          btmp(1, IR) = btmp(1, IR) - CONJG(dd(IDIR, 1)) * X(1, IR)
        END DO
      ELSE
        DO IR = 1, NRHS
          btmp(1, IR) = btmp(1, IR) - CONJG(dd(IDIR, 1)) * X(1, IR) - CONJG(DLDL(IDIR, 1)) * X(2, IR)
          DO J = 2, N - 1
            btmp(J, IR) = btmp(J, IR) - CONJG(DUDU(IDIR, J - 1)) * X(J - 1, IR) - CONJG(dd(IDIR, J)) * X(J, IR) &
                - CONJG(DLDL(IDIR, J)) * X(J + 1, IR)
          END DO
          btmp(N, IR) = btmp(N, IR) - CONJG(DUDU(IDIR, N - 1)) * X(N - 1, IR) - CONJG(dd(IDIR, N)) * X(N, IR)
        END DO
      END IF
    CASE DEFAULT
      INFO = -1
      RETURN
    END SELECT
    CALL ZGTTRS(TRANS, N, NRHS, DLF, DF, DUF, DU2, IPIV, btmp, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      RETURN
    END IF
    DO IR = 1, NRHS
      DO I = 1, N
        bd(IDIR, I, IR) = btmp(I, IR)
      END DO
    END DO
  END DO
END SUBROUTINE ZGTSVX_DV
