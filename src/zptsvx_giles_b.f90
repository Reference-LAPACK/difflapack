!  ZPTSVX_B
!  =====================================================================
SUBROUTINE ZPTSVX_B(N, NRHS, DF, EF, DD, ED, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DF(*)
  COMPLEX*16, INTENT(IN) :: EF(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: DD(N)
  COMPLEX*16, INTENT(OUT) :: ED(MAX(1, N - 1))
  COMPLEX*16, INTENT(INOUT) :: BDB(LDB, *)

  INTEGER :: I, J, K, NM1

  EXTERNAL :: ZPTTRS

  INFO = 0
  NM1 = N - 1

  CALL ZPTTRS('L', N, NRHS, DF, EF, BDB, LDB, INFO)
  IF (INFO /= 0) RETURN

  DO I = 1, N
    DD(I) = 0.0d0
    DO K = 1, NRHS
      DD(I) = DD(I) - DBLE(DCONJG(BDB(I, K))*X(I, K))
    END DO
  END DO

  IF (NM1 >= 1) THEN
    DO J = 1, NM1
      ED(J) = (0.0d0, 0.0d0)
      DO K = 1, NRHS
        ED(J) = ED(J) - BDB(J + 1, K)*DCONJG(X(J, K)) - DCONJG(BDB(J, K))*X(J + 1, K)
      END DO
    END DO
  END IF
END SUBROUTINE ZPTSVX_B
