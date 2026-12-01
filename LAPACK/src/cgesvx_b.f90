!  CGESVX_B: Reverse adjoint after CGESVX (LU in AF, solution in X, not in B).
!  Same algebra as CGESV_B with CGETRS('C'|'C') and A_bar = -B_bar * X^T.
!
!  =====================================================================
SUBROUTINE CGESVX_B(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  COMPLEX, INTENT(OUT) :: ADB(LDAF, *)
  COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  CHARACTER(1) :: TS
  INTEGER :: I, J, INFO_RS

  EXTERNAL :: CGETRS, CGEMM

  INFO = 0
  IF (TRANS == 'N' .or. TRANS == 'n') THEN
    TS = 'C'
  ELSE
    TS = 'N'
  END IF

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0e0,0.0e0)
    END DO
  END DO

  CALL CGETRS(TS, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
  INFO = INFO_RS
  IF (INFO /= 0) RETURN

  !  ADB = -Z * X^T when TRANS='N' (Z = A^{-1} X_bar); ADB = -X * Z^T when TRANS='T'.
  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0,0.0e0), BDB, LDB, X, LDX, (0.0e0,0.0e0), ADB, LDAF)
  CASE ('T', 't', 'C', 'c')
    CALL CGEMM('N', 'C', N, N, NRHS, (-1.0e0,0.0e0), X, LDX, BDB, LDB, (0.0e0,0.0e0), ADB, LDAF)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT
END SUBROUTINE CGESVX_B
