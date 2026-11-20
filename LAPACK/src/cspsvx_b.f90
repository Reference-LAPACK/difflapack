!  CSPSVX_B (complex symmetric packed; same A^{-H} trick as CSPSV_B).
!  =====================================================================
SUBROUTINE CSPSVX_B(UPLO, N, NRHS, AFP, ADB, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AFP(*), X(LDX, *)
  COMPLEX, INTENT(OUT) :: ADB(*)
  COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, IR

  EXTERNAL :: CSPTRS

  INFO = 0

  DO IR = 1, NRHS
    DO I = 1, N
      BDB(I, IR) = CONJG(BDB(I, IR))
    END DO
  END DO

  CALL CSPTRS(UPLO, N, NRHS, AFP, IPIV, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO IR = 1, NRHS
    DO I = 1, N
      BDB(I, IR) = CONJG(BDB(I, IR))
    END DO
  END DO

  IF (UPLO == 'L' .or. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        K = I + (J - 1)*(2*N - J)/2
        ADB(K) = (0.0e0, 0.0e0)
        DO IR = 1, NRHS
          ADB(K) = ADB(K) + BDB(I, IR)*CONJG(X(J, IR)) + BDB(J, IR)*CONJG(X(I, IR))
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
        ADB(K) = (0.0e0, 0.0e0)
        DO IR = 1, NRHS
          ADB(K) = ADB(K) + BDB(I, IR)*CONJG(X(J, IR)) + BDB(J, IR)*CONJG(X(I, IR))
        END DO
        IF (I == J) THEN
          ADB(K) = -0.5d0*ADB(K)
        ELSE
          ADB(K) = -ADB(K)
        END IF
      END DO
    END DO
  END IF
END SUBROUTINE CSPSVX_B
