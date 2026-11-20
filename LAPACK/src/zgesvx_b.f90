!  ZGESVX_B: Reverse adjoint after DGESVX (LU in AF, solution in X, not in B).
!  Same algebra as DGESV_B with ZGETRS('C'|'C') and A_bar = -B_bar * X^T.
!
!  =====================================================================
SUBROUTINE ZGESVX_B(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE COMPLEX, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  DOUBLE COMPLEX, INTENT(OUT) :: ADB(LDAF, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: BDB(LDB, *)

  CHARACTER(1) :: TS
  INTEGER :: I, J, INFO_RS

  EXTERNAL :: ZGETRS, ZGEMM

  INFO = 0
  IF (TRANS == 'N' .or. TRANS == 'n') THEN
    TS = 'C'
  ELSE
    TS = 'N'
  END IF

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = (0.0d0,0.0d0)
    END DO
  END DO

  CALL ZGETRS(TS, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
  INFO = INFO_RS
  IF (INFO /= 0) RETURN

  !  ADB = -Z * X^T when TRANS='N' (Z = A^{-1} X_bar); ADB = -X * Z^T when TRANS='T'.
  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL ZGEMM('N', 'C', N, N, NRHS, (-1.0d0,0.0d0), BDB, LDB, X, LDX, (0.0d0,0.0d0), ADB, LDAF)
  CASE ('T', 't', 'C', 'c')
    CALL ZGEMM('N', 'C', N, N, NRHS, (-1.0d0,0.0d0), X, LDX, BDB, LDB, (0.0d0,0.0d0), ADB, LDAF)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT
END SUBROUTINE ZGESVX_B
