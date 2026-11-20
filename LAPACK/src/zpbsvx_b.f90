!  ZPBSVX_B
!  =====================================================================
SUBROUTINE ZPBSVX_B(UPLO, N, KD, NRHS, AFB, ADB, LDAFB, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, KD, NRHS, LDAFB, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(IN) :: AFB(LDAFB, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(LDAFB, *)
  COMPLEX*16, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, ILO, IHI, KR, INFO_RS
  LOGICAL :: LOWER

  EXTERNAL :: ZPBTRS

  INFO = 0
  LOWER = UPLO == 'L' .OR. UPLO == 'l'
  CALL ZPBTRS(UPLO, N, KD, NRHS, AFB, LDAFB, BDB, LDB, INFO_RS)
  IF (INFO_RS /= 0) THEN
    INFO = INFO_RS
    RETURN
  END IF

  ADB(1:LDAFB, 1:N) = (0.0d0, 0.0d0)
  IF (LOWER) THEN
    DO J = 1, N
      IHI = MIN(N, J + KD)
      DO I = J, IHI
        KR = 1 + I - J
        DO K = 1, NRHS
          ADB(KR, J) = ADB(KR, J) + BDB(I, K) * DCONJG(X(J, K)) + DCONJG(BDB(J, K)) * X(I, K)
        END DO
        IF (I == J) THEN
          ADB(KR, J) = -0.5d0 * ADB(KR, J)
        ELSE
          ADB(KR, J) = -ADB(KR, J)
        END IF
      END DO
    END DO
  ELSE
    DO J = 1, N
      ILO = MAX(1, J - KD)
      DO I = ILO, J
        KR = KD + 1 + I - J
        DO K = 1, NRHS
          ADB(KR, J) = ADB(KR, J) + BDB(I, K) * DCONJG(X(J, K)) + DCONJG(BDB(J, K)) * X(I, K)
        END DO
        IF (I == J) THEN
          ADB(KR, J) = -0.5d0 * ADB(KR, J)
        ELSE
          ADB(KR, J) = -ADB(KR, J)
        END IF
      END DO
    END DO
  END IF
END SUBROUTINE ZPBSVX_B
