!  DGESVX_B: Reverse adjoint after DGESVX (LU in AF, solution in X, not in B).
!  Same algebra as DGESV_B with DGETRS('T'|'C') and A_bar = -B_bar * X^T.
!
!  =====================================================================
SUBROUTINE DGESVX_B(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  DOUBLE PRECISION, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  DOUBLE PRECISION, INTENT(OUT) :: ADB(LDAF, *)
  DOUBLE PRECISION, INTENT(INOUT) :: BDB(LDB, *)

  CHARACTER(1) :: TS
  INTEGER :: I, J, INFO_RS

  EXTERNAL :: DGETRS, DGEMM

  INFO = 0
  IF (TRANS == 'T' .or. TRANS == 't') THEN
    TS = 'N'
  ELSE IF (TRANS == 'N' .or. TRANS == 'n') THEN
    TS = 'T'
  ELSE
    TS = 'C'
  END IF

  DO J = 1, N
    DO I = 1, N
      ADB(I, J) = 0.0d0
    END DO
  END DO

  CALL DGETRS(TS, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
  INFO = INFO_RS
  IF (INFO /= 0) RETURN

  !  ADB = -Z * X^T when TRANS='N' (Z = A^{-1} X_bar); ADB = -X * Z^T when TRANS='T'.
  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL DGEMM('N', 'T', N, N, NRHS, -1.0d0, BDB, LDB, X, LDX, 0.0d0, ADB, LDAF)
  CASE ('T', 't')
    CALL DGEMM('N', 'T', N, N, NRHS, -1.0d0, X, LDX, BDB, LDB, 0.0d0, ADB, LDAF)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT
END SUBROUTINE DGESVX_B
