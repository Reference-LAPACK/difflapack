!  ZPOSVX_B (Hermitian A_bar in full storage).
!  =====================================================================
SUBROUTINE ZPOSVX_B(UPLO, N, NRHS, AF, ADB, LDAF, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX*16, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K

  EXTERNAL :: ZPOTRS

  INFO = 0
  CALL ZPOTRS(UPLO, N, NRHS, AF, LDAF, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0d0, 0.0d0)
      DO K = 1, NRHS
        ADB(I, J) = ADB(I, J) + BDB(I, K)*DCONJG(X(J, K)) + DCONJG(BDB(J, K))*X(I, K)
      END DO
      ADB(I, J) = -0.5d0 * ADB(I, J)
    END DO
  END DO
END SUBROUTINE ZPOSVX_B
