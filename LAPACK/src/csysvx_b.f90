!  CSYSVX_B: Complex symmetric; A^{-H} on BDB (conj / CSYTRS / conj), then adb.
!  =====================================================================
SUBROUTINE CSYSVX_B(UPLO, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, IR

  EXTERNAL :: CSYTRS

  INFO = 0

  DO IR = 1, NRHS
    DO I = 1, N
      BDB(I, IR) = CONJG(BDB(I, IR))
    END DO
  END DO

  CALL CSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO IR = 1, NRHS
    DO I = 1, N
      BDB(I, IR) = CONJG(BDB(I, IR))
    END DO
  END DO

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0e0, 0.0e0)
      DO K = 1, NRHS
        ADB(I, J) = ADB(I, J) + BDB(I, K)*CONJG(X(J, K)) + BDB(J, K)*CONJG(X(I, K))
      END DO
      ADB(I, J) = -0.5d0 * ADB(I, J)
    END DO
  END DO
END SUBROUTINE CSYSVX_B
