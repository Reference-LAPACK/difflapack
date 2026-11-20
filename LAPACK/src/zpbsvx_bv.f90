!  ZPBSVX_BV
!  =====================================================================
SUBROUTINE ZPBSVX_BV(UPLO, N, KD, NRHS, AFB, ADB, LDAFB, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, KD, NRHS, LDAFB, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(IN) :: AFB(LDAFB, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(NDIR, LDAFB, N)
  COMPLEX*16, INTENT(INOUT) :: BDB(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR, ILO, IHI, KR, INFO_RS
  LOGICAL :: LOWER
  COMPLEX*16 :: BTMP(LDB, NRHS)

  EXTERNAL :: ZPBTRS

  INFO = 0
  LOWER = UPLO == 'L' .OR. UPLO == 'l'
  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL ZPBTRS(UPLO, N, KD, NRHS, AFB, LDAFB, BTMP, LDB, INFO_RS)
    IF (INFO_RS /= 0) THEN
      INFO = INFO_RS
      RETURN
    END IF
    DO K = 1, NRHS
      DO I = 1, N
        BDB(IDIR, I, K) = BTMP(I, K)
      END DO
    END DO
  END DO

  DO IDIR = 1, NDIR
    adb(IDIR, 1:LDAFB, 1:N) = (0.0d0, 0.0d0)
    IF (LOWER) THEN
      DO J = 1, N
        IHI = MIN(N, J + KD)
        DO I = J, IHI
          KR = 1 + I - J
          DO K = 1, NRHS
            adb(IDIR, KR, J) = adb(IDIR, KR, J) + bdb(IDIR, I, K) * DCONJG(X(J, K)) + DCONJG(bdb(IDIR, J, K)) * X(I, K)
          END DO
          IF (I == J) THEN
            adb(IDIR, KR, J) = -0.5d0 * adb(IDIR, KR, J)
          ELSE
            adb(IDIR, KR, J) = -adb(IDIR, KR, J)
          END IF
        END DO
      END DO
    ELSE
      DO J = 1, N
        ILO = MAX(1, J - KD)
        DO I = ILO, J
          KR = KD + 1 + I - J
          DO K = 1, NRHS
            adb(IDIR, KR, J) = adb(IDIR, KR, J) + bdb(IDIR, I, K) * DCONJG(X(J, K)) + DCONJG(bdb(IDIR, J, K)) * X(I, K)
          END DO
          IF (I == J) THEN
            adb(IDIR, KR, J) = -0.5d0 * adb(IDIR, KR, J)
          ELSE
            adb(IDIR, KR, J) = -adb(IDIR, KR, J)
          END IF
        END DO
      END DO
    END IF
  END DO
END SUBROUTINE ZPBSVX_BV
