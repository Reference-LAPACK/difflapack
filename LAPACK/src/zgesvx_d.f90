!  ZGESVX_D: Forward tangent after DGESVX (FACT='N', no equilibration): reuse LU in AF.
!  Primal leaves A unchanged; AF holds LU; X holds the solution.  Tangent:
!    dX = A^{-1}(dB - dA X)  via ZGETRS on AF (same algebra as DGESV_D).
!
!  Iterative refinement in DGESVX is ignored; this matches the implicit Jacobian
!  of the one-shot triangular solve stage.
!
!  =====================================================================
SUBROUTINE ZGESVX_D(TRANS, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE COMPLEX, INTENT(IN) :: AD(LDA, *)
  DOUBLE COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: INFO_RS

  EXTERNAL :: ZGEMM, ZGETRS

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL ZGEMM('N', 'N', N, NRHS, N, (-1.0d0,0.0d0), AD, LDA, X, LDX, (1.0d0,0.0d0), BD, LDB)
  CASE ('T', 't', 'C', 'c')
    CALL ZGEMM('C', 'N', N, NRHS, N, (-1.0d0,0.0d0), AD, LDA, X, LDX, (1.0d0,0.0d0), BD, LDB)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL ZGETRS(TRANS, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE ZGESVX_D
