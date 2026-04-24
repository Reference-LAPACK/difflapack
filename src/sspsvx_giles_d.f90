!  SSPSVX_D: Forward tangent after SSPSVX (packed Bunch–Kaufman in AFP, solution in X).
!  dX = A^{-1}(dB - dA X) via SSPMV + SSPTRS.  RFS ignored.
!
!  =====================================================================
SUBROUTINE SSPSVX_D(UPLO, N, NRHS, DAP, AFP, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(IN) :: DAP(*), AFP(*), X(LDX, *)
  REAL, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: IR, INFO_RS

  EXTERNAL :: SSPMV, SSPTRS

  INFO = 0
  DO IR = 1, NRHS
    CALL SSPMV(UPLO, N, -1.0E0, DAP, X(1, IR), 1, 1.0E0, BD(1, IR), 1)
  END DO
  CALL SSPTRS(UPLO, N, NRHS, AFP, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE SSPSVX_D
