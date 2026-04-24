!  ZPTSVX_D (D real diagonal, E sub/super complex; factors DF, EF).
!  =====================================================================
SUBROUTINE ZPTSVX_D(N, NRHS, DD, DE, DF, EF, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DD(N)
  COMPLEX*16, INTENT(IN) :: DE(MAX(1, N - 1))
  DOUBLE PRECISION, INTENT(IN) :: DF(*)
  COMPLEX*16, INTENT(IN) :: EF(*), X(LDX, *)
  COMPLEX*16, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: I, IR, INFO_RS

  EXTERNAL :: ZPTTRS

  INFO = 0
  DO IR = 1, NRHS
    DO I = 1, N
      BD(I, IR) = BD(I, IR) - DD(I)*X(I, IR)
      IF (N > 1) THEN
        IF (I > 1) BD(I, IR) = BD(I, IR) - de( I - 1)*X(I - 1, IR)
        IF (I < N) BD(I, IR) = BD(I, IR) - DCONJG(de( I))*X(I + 1, IR)
      END IF
    END DO
  END DO
  CALL ZPTTRS('L', N, NRHS, DF, EF, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE ZPTSVX_D
