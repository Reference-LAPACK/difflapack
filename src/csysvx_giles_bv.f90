!  CSYSVX_BV: Complex symmetric — same conj / CSYTRS / conj pattern as CSYSVX_B, per direction.
!  =====================================================================
SUBROUTINE CSYSVX_BV(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: ADB(NDIR, LDAF, N)
  COMPLEX, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR
  COMPLEX :: BTMP(LDB, NRHS)

  EXTERNAL :: CSYTRS

  INFO = 0

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO

    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = CONJG(BTMP(I, K))
      END DO
    END DO

    CALL CSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN

    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = CONJG(BTMP(I, K))
      END DO
    END DO

    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO

    DO J = 1, N
      DO I = 1, N
        ADB(IDIR, I, J) = (0.0e0, 0.0e0)
        DO K = 1, NRHS
          ADB(IDIR, I, J) = ADB(IDIR, I, J) + BTMP(I, K)*CONJG(X(J, K)) + BTMP(J, K)*CONJG(X(I, K))
        END DO
        ADB(IDIR, I, J) = -0.5e0 * ADB(IDIR, I, J)
      END DO
    END DO
  END DO
END SUBROUTINE CSYSVX_BV
