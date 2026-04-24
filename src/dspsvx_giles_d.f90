!  DSPSVX_D: Forward tangent after DSPSVX (packed Bunch–Kaufman in AFP, solution in X).
!  dX = A^{-1}(dB - dA X) via DSPMV + DSPTRS.  RFS ignored.
!
!  =====================================================================
SUBROUTINE DSPSVX_D(UPLO, N, NRHS, DAP, AFP, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: DAP(*), AFP(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: IR, INFO_RS

  EXTERNAL :: DSPMV, DSPTRS

  INFO = 0
  DO IR = 1, NRHS
    CALL DSPMV(UPLO, N, -1.0D0, DAP, X(1, IR), 1, 1.0D0, BD(1, IR), 1)
  END DO
  CALL DSPTRS(UPLO, N, NRHS, AFP, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE DSPSVX_D
