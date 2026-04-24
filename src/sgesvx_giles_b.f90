!  SGESVX_B: Reverse adjoint after SGESVX (LU in AF, solution in X, not in B).
!  Same algebra as DGESV_B with SGETRS('T'|'C') and A_bar = -B_bar * X^T.
!
!  =====================================================================
SUBROUTINE SGESVX_B(TRANS, N, NRHS, AF, ADB, LDAF, IPIV, X, BDB, LDX, LDB, INFO)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: TRANS
  INTEGER, INTENT(IN) :: N, NRHS, LDAF, LDX, LDB
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  REAL, INTENT(IN) :: AF(LDAF, *), X(LDX, *)
  REAL, INTENT(OUT) :: ADB(LDAF, *)
  REAL, INTENT(INOUT) :: BDB(LDB, *)

  CHARACTER(1) :: TS
  INTEGER :: I, J, INFO_RS

  EXTERNAL :: SGETRS, SGEMM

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
      ADB(I, J) = 0.0E0
    END DO
  END DO

  CALL SGETRS(TS, N, NRHS, AF, LDAF, IPIV, BDB, LDB, INFO_RS)
  INFO = INFO_RS
  IF (INFO /= 0) RETURN

  SELECT CASE (TRANS)
  CASE ('N', 'n')
    CALL SGEMM('N', 'T', N, N, NRHS, -1.0E0, BDB, LDB, X, LDX, 0.0E0, ADB, LDAF)
  CASE ('T', 't')
    CALL SGEMM('N', 'T', N, N, NRHS, -1.0E0, X, LDX, BDB, LDB, 0.0E0, ADB, LDAF)
  CASE DEFAULT
    INFO = -1
    RETURN
  END SELECT
END SUBROUTINE SGESVX_B
