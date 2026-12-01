!  ZGBSVX_B: Reverse band adjoint (AFB factors, cotangent w.r.t. original AB storage).
!
!  =====================================================================
SUBROUTINE ZGBSVX_B(TRANS, N, KL, KU, NRHS, AFB, ADB, LDAFB, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, KL, KU, NRHS, LDAFB, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE COMPLEX, INTENT(IN) :: AFB(LDAFB, *), X(LDX, *)
  DOUBLE COMPLEX, INTENT(OUT) :: ADB(LDAFB, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  CHARACTER(1) :: TS
  INTEGER :: I, J, K, ILO, IHI, KD, INFO_RS

  EXTERNAL :: ZGBTRS

  INFO = 0
  IF (TRANS == 'N' .OR. TRANS == 'n') THEN
    TS = 'C'
  ELSE
    TS = 'N'
  END IF

  CALL ZGBTRS(TS, N, KL, KU, NRHS, AFB, LDAFB, IPIV, BDB, LDB, INFO_RS)
  IF (INFO_RS /= 0) THEN
    INFO = INFO_RS
    RETURN
  END IF

  ADB(1:LDAFB, 1:N) = (0.0D0, 0.0D0)
  IF (TRANS == 'N' .OR. TRANS == 'n') THEN
    DO J = 1, N
      ILO = MAX(1, J - KU)
      IHI = MIN(N, J + KL)
      DO I = ILO, IHI
        KD = KU + 1 + I - J
        DO K = 1, NRHS
          ADB(KD, J) = ADB(KD, J) - BDB(I, K) * CONJG(X(J, K))
        END DO
      END DO
    END DO
  ELSE
    DO J = 1, N
      ILO = MAX(1, J - KU)
      IHI = MIN(N, J + KL)
      DO I = ILO, IHI
        KD = KU + 1 + I - J
        DO K = 1, NRHS
          ADB(KD, J) = ADB(KD, J) - CONJG(BDB(J, K)) * X(I, K)
        END DO
      END DO
    END DO
  END IF
END SUBROUTINE ZGBSVX_B
