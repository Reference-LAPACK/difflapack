!  SGETRS_B: Reverse mode for SGETRS (TRANS='N' or 'T', fixed pivots).
!
!  =====================================================================
SUBROUTINE SGETRS_B(trans, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  REAL, INTENT(OUT) :: adb(lda, *)
  REAL, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, info_rs

  EXTERNAL :: SGETRS, SGEMM

  info = 0
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't')) THEN
    info = -1
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0e0
    END DO
  END DO

  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL SGETRS('T', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL SGEMM('N', 'T', n, n, nrhs, -1.0e0, bdb, ldb, b, ldb, 0.0e0, adb, lda)
  ELSE
    CALL SGETRS('N', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL SGEMM('N', 'T', n, n, nrhs, -1.0e0, b, ldb, bdb, ldb, 0.0e0, adb, lda)
  END IF

END SUBROUTINE SGETRS_B
