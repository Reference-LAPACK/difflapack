!  CHESVX_BV
!  =====================================================================
SUBROUTINE CHESVX_BV(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: adb(NDIR, LDAF, N)
  COMPLEX, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR
  COMPLEX :: BTMP(LDB, NRHS)

  EXTERNAL :: CHETRS

  INFO = 0
  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL CHETRS(UPLO, N, NRHS, AF, LDAF, IPIV, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN
    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO

  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        adb(IDIR, I, J) = (0.0e0, 0.0e0)
        DO K = 1, NRHS
          adb(IDIR, I, J) = adb(IDIR, I, J) + bdb(IDIR, I, K)*CONJG(X(J, K)) + CONJG(bdb(IDIR, J, K))*X(I, K)
        END DO
        adb(IDIR, I, J) = -0.5d0 * adb(IDIR, I, J)
      END DO
    END DO
  END DO
END SUBROUTINE CHESVX_BV
