!  CPTSVX_B
!  =====================================================================
SUBROUTINE CPTSVX_B(N, NRHS, DF, EF, DD, ED, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(IN) :: DF(*)
  COMPLEX, INTENT(IN) :: EF(*), X(LDX, *)
  REAL, INTENT(OUT) :: DD(N)
  COMPLEX, INTENT(OUT) :: ED(MAX(1, N - 1))
  COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, NM1

  EXTERNAL :: CPTTRS

  INFO = 0
  NM1 = N - 1

  CALL CPTTRS('L', N, NRHS, DF, EF, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO I = 1, N
    DD(I) = 0.0e0
    DO K = 1, NRHS
      DD(I) = DD(I) - REAL(CONJG(BDB(I, K))*X(I, K))
    END DO
  END DO

  IF (NM1 >= 1) THEN
    DO J = 1, NM1
      ED(J) = (0.0e0, 0.0e0)
      DO K = 1, NRHS
        ED(J) = ED(J) - BDB(J + 1, K)*CONJG(X(J, K)) - CONJG(BDB(J, K))*X(J + 1, K)
      END DO
    END DO
  END IF
END SUBROUTINE CPTSVX_B
