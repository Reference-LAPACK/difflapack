!  DGETRS_B: Reverse mode for DGETRS after primal solve (TRANS='N' or 'T', fixed pivots).
!
!  TRANS='N': B_bar = solve(A^T, X_bar), A_bar = -B_bar X^T  (same as DGESV_B).
!  TRANS='T': B_bar = solve(A, X_bar),   A_bar = -X B_bar^T.
!
!  =====================================================================
SUBROUTINE DGETRS_B(trans, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, info_rs

  EXTERNAL :: DGETRS, DGEMM

  info = 0
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't')) THEN
    info = -1
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0d0
    END DO
  END DO

  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL DGETRS('T', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, bdb, ldb, b, ldb, 0.0d0, adb, lda)
  ELSE
    CALL DGETRS('N', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, b, ldb, bdb, ldb, 0.0d0, adb, lda)
  END IF

END SUBROUTINE DGETRS_B
