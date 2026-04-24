!  DSYSVX_BV: Vector reverse — per-direction DSYTRS on contiguous RHS, then symmetric A_bar.
!
!  =====================================================================
SUBROUTINE DSYSVX_BV(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: ADB(NDIR, LDAF, N)
  DOUBLE PRECISION, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR
  DOUBLE PRECISION :: BTMP(LDB, NRHS)

  EXTERNAL :: DSYTRS

  INFO = 0

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO

    CALL DSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN

    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO

    DO J = 1, N
      DO I = 1, N
        ADB(IDIR, I, J) = 0.0D0
        DO K = 1, NRHS
          ADB(IDIR, I, J) = ADB(IDIR, I, J) + BTMP(I, K)*X(J, K) + BTMP(J, K)*X(I, K)
        END DO
        ADB(IDIR, I, J) = -0.5D0*ADB(IDIR, I, J)
      END DO
    END DO
  END DO
END SUBROUTINE DSYSVX_BV
