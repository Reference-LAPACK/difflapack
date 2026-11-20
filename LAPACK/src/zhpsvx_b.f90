!  ZHPSVX_B
!  =====================================================================
SUBROUTINE ZHPSVX_B(UPLO, N, NRHS, AFP, ADB, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AFP(*), X(LDX, *)
  COMPLEX*16, INTENT(OUT) :: ADB(*)
  COMPLEX*16, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, IR

  EXTERNAL :: ZHPTRS

  INFO = 0
  CALL ZHPTRS(UPLO, N, NRHS, AFP, IPIV, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  IF (UPLO == 'L' .or. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        K = I + (J - 1)*(2*N - J)/2
        ADB(K) = (0.0d0, 0.0d0)
        DO IR = 1, NRHS
          ADB(K) = ADB(K) + BDB(I, IR)*DCONJG(X(J, IR)) + DCONJG(BDB(J, IR))*X(I, IR)
        END DO
        IF (I == J) THEN
          ADB(K) = -0.5d0*ADB(K)
        ELSE
          ADB(K) = -ADB(K)
        END IF
      END DO
    END DO
  ELSE
    DO J = 1, N
      DO I = 1, J
        K = I + (J - 1)*J/2
        ADB(K) = (0.0d0, 0.0d0)
        DO IR = 1, NRHS
          ADB(K) = ADB(K) + BDB(I, IR)*DCONJG(X(J, IR)) + DCONJG(BDB(J, IR))*X(I, IR)
        END DO
        IF (I == J) THEN
          ADB(K) = -0.5d0*ADB(K)
        ELSE
          ADB(K) = -ADB(K)
        END IF
      END DO
    END DO
  END IF
END SUBROUTINE ZHPSVX_B
