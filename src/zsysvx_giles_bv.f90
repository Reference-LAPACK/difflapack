!  ZSYSVX_BV: Same pattern as CSYSVX_BV; DCONJG for double-complex.
!  =====================================================================
SUBROUTINE ZSYSVX_BV(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(NDIR, LDAF, N)
  COMPLEX*16, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR
  COMPLEX*16 :: BTMP(LDB, NRHS)

  EXTERNAL :: ZSYTRS

  INFO = 0

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO

    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = DCONJG(BTMP(I, K))
      END DO
    END DO

    CALL ZSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN

    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = DCONJG(BTMP(I, K))
      END DO
    END DO

    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO

    DO J = 1, N
      DO I = 1, N
        ADB(IDIR, I, J) = (0.0d0, 0.0d0)
        DO K = 1, NRHS
          ADB(IDIR, I, J) = ADB(IDIR, I, J) + BTMP(I, K)*DCONJG(X(J, K)) + BTMP(J, K)*DCONJG(X(I, K))
        END DO
        ADB(IDIR, I, J) = -0.5d0 * ADB(IDIR, I, J)
      END DO
    END DO
  END DO
END SUBROUTINE ZSYSVX_BV
