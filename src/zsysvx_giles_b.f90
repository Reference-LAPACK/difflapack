!  ZSYSVX_B: Complex symmetric; A^{-H} on BDB (conj / ZSYTRS / conj), then adb.
!  =====================================================================
SUBROUTINE ZSYSVX_B(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX*16, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, IR

  EXTERNAL :: ZSYTRS

  INFO = 0

  DO IR = 1, NRHS
    DO I = 1, N
      BDB(I, IR) = DCONJG(BDB(I, IR))
    END DO
  END DO

  CALL ZSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO IR = 1, NRHS
    DO I = 1, N
      BDB(I, IR) = DCONJG(BDB(I, IR))
    END DO
  END DO

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0d0, 0.0d0)
      DO K = 1, NRHS
        ADB(I, J) = ADB(I, J) + BDB(I, K)*DCONJG(X(J, K)) + BDB(J, K)*DCONJG(X(I, K))
      END DO
      ADB(I, J) = -0.5d0 * ADB(I, J)
    END DO
  END DO
END SUBROUTINE ZSYSVX_B
