!  CTRTRS_B: Reverse adjoint for CTRTRS (DIAG='N' or 'U'; TRANS='N', 'T', or 'C').
!
!  TRANS='T': same pullback as CGETRS_B (triangular solves); see cgetrs_b.f90.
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

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0), czero = (0.0e0, 0.0e0)
  INTEGER :: i, j, ii, jj, info_rs, alloc_stat
  COMPLEX, ALLOCATABLE :: wrk(:, :)

  EXTERNAL :: CTRTRS, CGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't' &
       .OR. trans == 'C' .OR. trans == 'c')) THEN
    info = -1
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = czero
    END DO
  END DO

  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL CTRTRS(uplo, 'C', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL CGEMM('N', 'C', n, n, nrhs, neg_one, bdb, ldb, b, ldb, czero, adb, lda)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    ALLOCATE(wrk(n, n), stat=alloc_stat)
    IF (alloc_stat /= 0) THEN
      info = -100
      RETURN
    END IF
    CALL CGEMM('N', 'C', n, n, nrhs, one, b, ldb, bdb, ldb, czero, adb, lda)
    DO jj = 1, n
      DO ii = 1, n
        wrk(ii, jj) = adb(jj, ii)
      END DO
    END DO
    CALL CTRTRS(uplo, 'N', diag, n, n, a, lda, wrk, n, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(wrk)
      RETURN
    END IF
    DO jj = 1, n
      DO ii = 1, n
        adb(ii, jj) = -conjg(wrk(jj, ii))
      END DO
    END DO
    DEALLOCATE(wrk)
    DO jj = 1, nrhs
      DO ii = 1, n
        bdb(ii, jj) = conjg(bdb(ii, jj))
      END DO
    END DO
    CALL CTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO jj = 1, nrhs
      DO ii = 1, n
        bdb(ii, jj) = conjg(bdb(ii, jj))
      END DO
    END DO
  ELSE
    CALL CTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL CGEMM('N', 'C', n, n, nrhs, neg_one, b, ldb, bdb, ldb, czero, adb, lda)
  END IF

  IF (diag == 'U' .OR. diag == 'u') THEN
    DO i = 1, n
      adb(i, i) = czero
    END DO
  END IF

END SUBROUTINE CTRTRS_B
