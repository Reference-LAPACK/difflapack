!  ZSPSVX_BV
!  =====================================================================
SUBROUTINE ZSPSVX_BV(UPLO, N, NRHS, NPACK, AFP, ADB, IPIV, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, NPACK, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AFP(*), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(NDIR, NPACK)
  COMPLEX*16, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IR, IDIR
  COMPLEX*16 :: BTMP(LDB, NRHS)

  EXTERNAL :: ZSPTRS

  INFO = 0

  DO IDIR = 1, NDIR
    DO IR = 1, NRHS
      DO I = 1, N
        bdb(IDIR, I, IR) = DCONJG(bdb(IDIR, I, IR))
      END DO
    END DO
    DO IR = 1, NRHS
      DO I = 1, N
        BTMP(I, IR) = BDB(IDIR, I, IR)
      END DO
    END DO
    CALL ZSPTRS(UPLO, N, NRHS, AFP, IPIV, BTMP, LDB, INFO)
    IF (INFO /= 0) RETURN
    DO IR = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, IR) = BTMP(I, IR)
      END DO
    END DO
    DO IR = 1, NRHS
      DO I = 1, N
        bdb(IDIR, I, IR) = DCONJG(bdb(IDIR, I, IR))
      END DO
    END DO
  END DO

  IF (UPLO == 'L' .or. UPLO == 'l') THEN
    DO IDIR = 1, NDIR
      DO J = 1, N
        DO I = J, N
          K = I + (J - 1)*(2*N - J)/2
          adb(IDIR, K) = (0.0d0, 0.0d0)
          DO IR = 1, NRHS
            adb(IDIR, K) = adb(IDIR, K) + bdb(IDIR, I, IR)*DCONJG(X(J, IR)) + bdb(IDIR, J, IR)*DCONJG(X(I, IR))
          END DO
          IF (I == J) THEN
            adb(IDIR, K) = -0.5d0*adb(IDIR, K)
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
          adb(IDIR, K) = (0.0d0, 0.0d0)
          DO IR = 1, NRHS
            adb(IDIR, K) = adb(IDIR, K) + bdb(IDIR, I, IR)*DCONJG(X(J, IR)) + bdb(IDIR, J, IR)*DCONJG(X(I, IR))
          END DO
          IF (I == J) THEN
            adb(IDIR, K) = -0.5d0*adb(IDIR, K)
          ELSE
            adb(IDIR, K) = -adb(IDIR, K)
          END IF
        END DO
      END DO
    END DO
  END IF
END SUBROUTINE ZSPSVX_BV
