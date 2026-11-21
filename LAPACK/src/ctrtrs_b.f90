!  CTRTRS_B: Reverse adjoint for CTRTRS (DIAG='N' or 'U'; TRANS='N' or 'T').
!
!  =====================================================================
SUBROUTINE CTRTRS_B(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(lda, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, info_rs

  EXTERNAL :: CTRTRS, CGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't' .OR. trans == 'C' .OR. trans == 'c')) THEN
    info = -1
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = (0.0e0,0.0e0)
    END DO
  END DO

  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL CTRTRS(uplo, 'C', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL CGEMM('N', 'C', n, n, nrhs, (-1.0e0,0.0e0), bdb, ldb, b, ldb, (0.0e0,0.0e0), adb, lda)
  ELSE
    CALL CTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL CGEMM('N', 'C', n, n, nrhs, (-1.0e0,0.0e0), b, ldb, bdb, ldb, (0.0e0,0.0e0), adb, lda)
  END IF

  IF (diag == 'U' .OR. diag == 'u') THEN
    DO i = 1, n
      adb(i, i) = (0.0e0,0.0e0)
    END DO
  END IF

END SUBROUTINE CTRTRS_B
