!  SPOSVX_BV
!
!  =====================================================================
SUBROUTINE SPOSVX_BV(UPLO, N, NRHS, AF, ADB, LDAF, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  REAL, INTENT(OUT) :: adb(NDIR, LDAF, N)
  REAL, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR
  REAL :: BTMP(LDB, NRHS)

  EXTERNAL :: SPOTRS

  INFO = 0
  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL SPOTRS(UPLO, N, NRHS, AF, LDAF, BTMP, LDB, INFO)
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
        adb(IDIR, I, J) = 0.0E0
        DO K = 1, NRHS
          adb(IDIR, I, J) = adb(IDIR, I, J) + bdb(IDIR, I, K) * X(J, K) + bdb(IDIR, J, K) * X(I, K)
        END DO
        adb(IDIR, I, J) = -0.5E0 * adb(IDIR, I, J)
      END DO
    END DO
  END DO
END SUBROUTINE SPOSVX_BV
