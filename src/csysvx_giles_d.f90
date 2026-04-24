!  CSYSVX_D: Complex symmetric expert — tangent via CSYTRS on AF.
!  =====================================================================
SUBROUTINE CSYSVX_D(UPLO, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AD(LDA, *), AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(INOUT) :: BD(LDB, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: INFO_RS

  EXTERNAL :: CGEMM, CSYTRS

  CALL CGEMM('N', 'N', N, NRHS, N, neg_one, AD, LDA, X, LDX, one, BD, LDB)
  CALL CSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE CSYSVX_D
