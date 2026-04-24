!  ZSYSVX_D: Complex symmetric expert — tangent via ZSYTRS on AF.
!  =====================================================================
SUBROUTINE ZSYSVX_D(UPLO, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: UPLO
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AD(LDA, *), AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(INOUT) :: BD(LDB, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: INFO_RS

  EXTERNAL :: ZGEMM, ZSYTRS

  CALL ZGEMM('N', 'N', N, NRHS, N, neg_one, AD, LDA, X, LDX, one, BD, LDB)
  CALL ZSYTRS(UPLO, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE ZSYSVX_D
