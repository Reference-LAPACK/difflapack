!  DTRTRS_B: Reverse adjoint for DTRTRS (DIAG='N' or 'U'; TRANS='N' or 'T').
!
!  =====================================================================
SUBROUTINE DTRTRS_B(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, info_rs

  EXTERNAL :: DTRTRS, DGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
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
    CALL DTRTRS(uplo, 'T', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, bdb, ldb, b, ldb, 0.0d0, adb, lda)
  ELSE
    CALL DTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, b, ldb, bdb, ldb, 0.0d0, adb, lda)
  END IF

  IF (diag == 'U' .OR. diag == 'u') THEN
    DO i = 1, n
      adb(i, i) = 0.0d0
    END DO
  END IF

END SUBROUTINE DTRTRS_B
