!  DPPSVX_D: Forward tangent after DPPSVX (SPD packed Cholesky in AFP, solution in X).
!  dX = A^{-1}(dB - dA X) via DSPMV + DPPTRS on AFP.  RFS/equilibration ignored.
!
!  =====================================================================
SUBROUTINE DPPSVX_D(UPLO, N, NRHS, DAP, AFP, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  DOUBLE PRECISION, INTENT(IN) :: DAP(*), AFP(*), X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: IR, INFO_RS

  EXTERNAL :: DSPMV, DPPTRS

  INFO = 0
  DO IR = 1, NRHS
    CALL DSPMV(UPLO, N, -1.0D0, DAP, X(1, IR), 1, 1.0D0, BD(1, IR), 1)
  END DO
  CALL DPPTRS(UPLO, N, NRHS, AFP, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE DPPSVX_D
