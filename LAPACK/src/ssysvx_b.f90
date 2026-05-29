!  SSYSVX_B: Reverse adjoint (AF, IPIV, solution X).
!
!  =====================================================================
SUBROUTINE SSYSVX_B(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  REAL, INTENT(OUT) :: ADB(LDAF, *)
  REAL, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K

  EXTERNAL :: SSYTRS

  INFO = 0

  CALL SSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = 0.0E0
      DO K = 1, NRHS
        ADB(I, J) = ADB(I, J) + BDB(I, K)*X(J, K) + BDB(J, K)*X(I, K)
      END DO
      ADB(I, J) = -0.5E0*ADB(I, J)
    END DO
  END DO
END SUBROUTINE SSYSVX_B
