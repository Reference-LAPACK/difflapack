!  SSYSVX_D: Forward tangent after SSYSVX (Bunch–Kaufman factors in AF, solution in X).
!  dX = A^{-1}(dB - dA X) via SSYTRS.  RFS ignored.
!
!  =====================================================================
SUBROUTINE SSYSVX_D(UPLO, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(IN) :: AD(LDA, *), AF(LDAF, *), X(LDX, *)
  REAL, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: INFO_RS

  EXTERNAL :: SGEMM, SSYTRS

  CALL SGEMM('N', 'N', N, NRHS, N, -1.0E0, AD, LDA, X, LDX, 1.0E0, BD, LDB)
  CALL SSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE SSYSVX_D
