!  DPTSVX_B: Reverse adjoint (factor DF, EF; solution X).
!
! =====================================================================
SUBROUTINE DPTSVX_B(N, NRHS, DF, EF, DD, ED, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DF(*), EF(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: DD(N), ED(MAX(1, N - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, NM1

  EXTERNAL :: DPTTRS

  INFO = 0
  NM1 = N - 1

  CALL DPTTRS(N, NRHS, DF, EF, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO I = 1, N
    DD(I) = 0.0D0
    DO K = 1, NRHS
      DD(I) = DD(I) - BDB(I, K)*X(I, K)
    END DO
  END DO

  IF (NM1 >= 1) THEN
    DO J = 1, NM1
      ED(J) = 0.0D0
      DO K = 1, NRHS
        ED(J) = ED(J) - BDB(J, K)*X(J + 1, K) - BDB(J + 1, K)*X(J, K)
      END DO
    END DO
  END IF
END SUBROUTINE DPTSVX_B
