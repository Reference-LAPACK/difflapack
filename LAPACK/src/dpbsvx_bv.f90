!  DPBSVX_BV
!
!  =====================================================================
SUBROUTINE DPBSVX_BV(UPLO, N, KD, NRHS, AFB, ADB, LDAFB, X, BDB, LDX, LDB, INFO, NDIR)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, KD, NRHS, LDAFB, LDX, LDB, NDIR
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: AFB(LDAFB, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(NDIR, LDAFB, N)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(NDIR, LDB, NRHS)

  INTEGER :: I, J, K, IDIR, ILO, IHI, KR, INFO_RS
  LOGICAL :: LOWER
  DOUBLE PRECISION :: BTMP(LDB, NRHS)

  EXTERNAL :: DPBTRS

  INFO = 0
  LOWER = UPLO == 'L' .OR. UPLO == 'l'
  DO IDIR = 1, NDIR
    DO K = 1, NRHS
      DO I = 1, N
        BTMP(I, K) = BDB(IDIR, I, K)
      END DO
    END DO
    CALL DPBTRS(UPLO, N, KD, NRHS, AFB, LDAFB, BTMP, LDB, INFO_RS)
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
    adb(IDIR, 1:LDAFB, 1:N) = 0.0D0
    IF (LOWER) THEN
      DO J = 1, N
        IHI = MIN(N, J + KD)
        DO I = J, IHI
          KR = 1 + I - J
          DO K = 1, NRHS
            adb(IDIR, KR, J) = adb(IDIR, KR, J) + bdb(IDIR, I, K) * X(J, K) + bdb(IDIR, J, K) * X(I, K)
          END DO
          IF (I == J) THEN
            adb(IDIR, KR, J) = -0.5D0 * adb(IDIR, KR, J)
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
            adb(IDIR, KR, J) = adb(IDIR, KR, J) + bdb(IDIR, I, K) * X(J, K) + bdb(IDIR, J, K) * X(I, K)
          END DO
          IF (I == J) THEN
            adb(IDIR, KR, J) = -0.5D0 * adb(IDIR, KR, J)
          ELSE
            adb(IDIR, KR, J) = -adb(IDIR, KR, J)
          END IF
        END DO
      END DO
    END IF
  END DO
END SUBROUTINE DPBSVX_BV
