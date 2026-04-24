!  SPPSVX_D: Forward tangent after SPPSVX (SPD packed Cholesky in AFP, solution in X).
!  dX = A^{-1}(dB - dA X) via SSPMV + SPPTRS on AFP.  RFS/equilibration ignored.
!
!  =====================================================================
SUBROUTINE SPPSVX_D(UPLO, N, NRHS, DAP, AFP, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  REAL, INTENT(IN) :: DAP(*), AFP(*), X(LDX, *)
  REAL, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: IR, INFO_RS

  EXTERNAL :: SSPMV, SPPTRS

  INFO = 0
  DO IR = 1, NRHS
    CALL SSPMV(UPLO, N, -1.0E0, DAP, X(1, IR), 1, 1.0E0, BD(1, IR), 1)
  END DO
  CALL SPPTRS(UPLO, N, NRHS, AFP, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE SPPSVX_D
