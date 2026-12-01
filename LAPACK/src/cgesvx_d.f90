!  CGESVX_D: Forward tangent after CGESVX (FACT='N', no equilibration): reuse LU in AF.
!  Primal leaves A unchanged; AF holds LU; X holds the solution.  Tangent:
!    dX = A^{-1}(dB - dA X)  via CGETRS on AF (same algebra as CGESV_D).
!
!  Iterative refinement in CGESVX is ignored; this matches the implicit Jacobian
!  of the one-shot triangular solve stage.
!
!  =====================================================================
SUBROUTINE CGESVX_D(TRANS, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AD(LDA, *)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: INFO_RS

  EXTERNAL :: CGEMM, CGETRS

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL CGEMM('N', 'N', N, NRHS, N, (-1.0e0,0.0e0), AD, LDA, X, LDX, (1.0e0,0.0e0), BD, LDB)
  CASE ('T', 't', 'C', 'c')
    CALL CGEMM('C', 'N', N, NRHS, N, (-1.0e0,0.0e0), AD, LDA, X, LDX, (1.0e0,0.0e0), BD, LDB)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL CGETRS(TRANS, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE CGESVX_D
