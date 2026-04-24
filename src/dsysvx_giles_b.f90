!  DSYSVX_B: Reverse adjoint (AF, IPIV, solution X).
!
!  =====================================================================
SUBROUTINE DSYSVX_B(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: ADB(LDAF, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K

  EXTERNAL :: DSYTRS

  INFO = 0

  CALL DSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = 0.0D0
      DO K = 1, NRHS
        ADB(I, J) = ADB(I, J) + BDB(I, K)*X(J, K) + BDB(J, K)*X(I, K)
      END DO
      ADB(I, J) = -0.5D0*ADB(I, J)
    END DO
  END DO
END SUBROUTINE DSYSVX_B
