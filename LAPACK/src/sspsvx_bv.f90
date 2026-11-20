!  SSPSVX_BV: Vector reverse — one SSPTRS with NRHS*NDIR, then packed ADB per direction.
!
!  =====================================================================
SUBROUTINE SSPSVX_BV(UPLO, N, NRHS, NPACK, AFP, ADB, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, NPACK, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(IN) :: AFP(*), X(LDX, *)
  REAL, INTENT(OUT) :: ADB(NDIR, NPACK)
  REAL, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IR, IDIR
  REAL :: BTMP(LDB, NRHS)

  EXTERNAL :: SSPTRS

  INFO = 0

  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL SSPTRS(UPLO, N, NRHS, AFP, IPIV, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN
    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO

  IF (UPLO == 'L' .or. UPLO == 'l') THEN
    DO IDIR = 1, NDIR
      DO J = 1, N
        DO I = J, N
          K = I + (J - 1)*(2*N - J)/2
          adb(IDIR, K) = 0.0E0
          DO IR = 1, NRHS
            adb(IDIR, K) = adb(IDIR, K) + bdb(IDIR, I, IR)*X(J, IR) + bdb(IDIR, J, IR)*X(I, IR)
          END DO
          IF (I == J) THEN
            adb(IDIR, K) = -0.5E0*adb(IDIR, K)
          ELSE
            adb(IDIR, K) = -adb(IDIR, K)
          END IF
        END DO
      END DO
    END DO
  ELSE
    DO IDIR = 1, NDIR
      DO J = 1, N
        DO I = 1, J
          K = I + (J - 1)*J/2
          adb(IDIR, K) = 0.0E0
          DO IR = 1, NRHS
            adb(IDIR, K) = adb(IDIR, K) + bdb(IDIR, I, IR)*X(J, IR) + bdb(IDIR, J, IR)*X(I, IR)
          END DO
          IF (I == J) THEN
            adb(IDIR, K) = -0.5E0*adb(IDIR, K)
          ELSE
            adb(IDIR, K) = -adb(IDIR, K)
          END IF
        END DO
      END DO
    END DO
  END IF
END SUBROUTINE SSPSVX_BV
