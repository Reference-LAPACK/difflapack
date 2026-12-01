!  ZGESVX_D: Forward tangent after ZGESVX (FACT='N', no equilibration): reuse LU in AF.
!  Primal leaves A unchanged; AF holds LU; X holds the solution.  Tangent:
!    dX = A^{-1}(dB - dA X)  via ZGETRS on AF (same algebra as ZGESV_D).
!
!  =====================================================================
SUBROUTINE ZGESVX_D(TRANS, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(IN) :: AD(LDA, *)
  COMPLEX*16, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX*16, INTENT(INOUT) :: BD(LDB, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: INFO_RS

  EXTERNAL :: ZGEMM, ZGETRS

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL ZGEMM('N', 'N', N, NRHS, N, neg_one, AD, LDA, X, LDX, one, BD, LDB)
  CASE ('T', 't')
    CALL ZGEMM('T', 'N', N, NRHS, N, neg_one, AD, LDA, X, LDX, one, BD, LDB)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL ZGETRS(TRANS, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE ZGESVX_D
