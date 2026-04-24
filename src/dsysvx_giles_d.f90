!  DSYSVX_D: Forward tangent after DSYSVX (Bunch–Kaufman factors in AF, solution in X).
!  dX = A^{-1}(dB - dA X) via DSYTRS.  RFS ignored.
!
!  =====================================================================
SUBROUTINE DSYSVX_D(UPLO, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: AD(LDA, *), AF(LDAF, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: INFO_RS

  EXTERNAL :: DGEMM, DSYTRS

  CALL DGEMM('N', 'N', N, NRHS, N, -1.0D0, AD, LDA, X, LDX, 1.0D0, BD, LDB)
  CALL DSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE DSYSVX_D
