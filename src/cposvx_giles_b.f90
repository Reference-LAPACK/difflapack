!  CPOSVX_B (Hermitian A_bar in full storage).
!  =====================================================================
SUBROUTINE CPOSVX_B(UPLO, N, NRHS, AF, ADB, LDAF, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K

  EXTERNAL :: CPOTRS

  INFO = 0
  CALL CPOTRS(UPLO, N, NRHS, AF, LDAF, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0e0, 0.0e0)
      DO K = 1, NRHS
        ADB(I, J) = ADB(I, J) + BDB(I, K)*CONJG(X(J, K)) + CONJG(BDB(J, K))*X(I, K)
      END DO
      ADB(I, J) = -0.5d0 * ADB(I, J)
    END DO
  END DO
END SUBROUTINE CPOSVX_B
