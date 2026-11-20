!  DPPSVX_B: Reverse adjoint (packed AFP, solution X; cotangents for B in BDB).
!
!  =====================================================================
SUBROUTINE DPPSVX_B(UPLO, N, NRHS, AFP, ADB, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: AFP(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: ADB(*)
  DOUBLE PRECISION, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, IR

  EXTERNAL :: DPPTRS

  INFO = 0

  CALL DPPTRS(UPLO, N, NRHS, AFP, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  IF (UPLO == 'L' .or. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        K = I + (J - 1)*(2*N - J)/2
        ADB(K) = 0.0D0
        DO IR = 1, NRHS
          ADB(K) = ADB(K) + BDB(I, IR)*X(J, IR) + BDB(J, IR)*X(I, IR)
        END DO
        IF (I == J) THEN
          ADB(K) = -0.5D0*ADB(K)
        ELSE
          ADB(K) = -ADB(K)
        END IF
      END DO
    END DO
  ELSE
    DO J = 1, N
      DO I = 1, J
        K = I + (J - 1)*J/2
        ADB(K) = 0.0D0
        DO IR = 1, NRHS
          ADB(K) = ADB(K) + BDB(I, IR)*X(J, IR) + BDB(J, IR)*X(I, IR)
        END DO
        IF (I == J) THEN
          ADB(K) = -0.5D0*ADB(K)
        ELSE
          ADB(K) = -ADB(K)
        END IF
      END DO
    END DO
  END IF
END SUBROUTINE DPPSVX_B
