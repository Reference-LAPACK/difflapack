!  ZPOSVX_BV
!  =====================================================================
SUBROUTINE ZPOSVX_BV(UPLO, N, NRHS, AF, ADB, LDAF, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(NDIR, LDAF, N)
  COMPLEX*16, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR
  COMPLEX*16 :: BTMP(LDB, NRHS)

  EXTERNAL :: ZPOTRS

  INFO = 0
  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL ZPOTRS(UPLO, N, NRHS, AF, LDAF, BTMP, LDB, INFO)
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
        adb(IDIR, I, J) = (0.0d0, 0.0d0)
        DO K = 1, NRHS
          adb(IDIR, I, J) = adb(IDIR, I, J) + bdb(IDIR, I, K)*DCONJG(X(J, K)) + DCONJG(bdb(IDIR, J, K))*X(I, K)
        END DO
        adb(IDIR, I, J) = -0.5d0 * adb(IDIR, I, J)
      END DO
    END DO
  END DO
END SUBROUTINE ZPOSVX_BV
