!  SGESVX_D: Forward tangent after SGESVX (FACT='N', no equilibration): reuse LU in AF.
!  Primal leaves A unchanged; AF holds LU; X holds the solution.  Tangent:
!    dX = A^{-1}(dB - dA X)  via SGETRS on AF (same algebra as DGESV_D).
!
!  Iterative refinement in SGESVX is ignored; this matches the implicit Jacobian
!  of the one-shot triangular solve stage.
!
!  =====================================================================
SUBROUTINE SGESVX_D(TRANS, N, NRHS, AD, LDA, AF, LDAF, IPIV, X, LDX, BD, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDA, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(IN) :: AD(LDA, *)
  REAL, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  REAL, INTENT(INOUT) :: BD(LDB, *)

  INTEGER :: INFO_RS

  EXTERNAL :: SGEMM, SGETRS

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL SGEMM('N', 'N', N, NRHS, N, -1.0E0, AD, LDA, X, LDX, 1.0E0, BD, LDB)
  CASE ('T', 't')
    CALL SGEMM('T', 'N', N, NRHS, N, -1.0E0, AD, LDA, X, LDX, 1.0E0, BD, LDB)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT

  CALL SGETRS(TRANS, N, NRHS, AF, LDAF, IPIV, BD, LDB, INFO_RS)
  INFO = INFO_RS
END SUBROUTINE SGESVX_D
