!  ZTRTRS_B: Reverse adjoint for ZTRTRS (DIAG='N' or 'U'; TRANS='N', 'T', or 'C').
!
!  TRANS='T': same pullback as ZGETRS_B (triangular solves); see zgetrs_giles_b.f90.
!
!  =====================================================================
SUBROUTINE ZTRTRS_B(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(OUT) :: adb(lda, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  DOUBLE COMPLEX, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0), czero = (0.0d0, 0.0d0)
  INTEGER :: i, j, ii, jj, info_rs, alloc_stat
  DOUBLE COMPLEX, ALLOCATABLE :: wrk(:, :)

  EXTERNAL :: ZTRTRS, ZGEMM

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
    CALL ZTRTRS(uplo, 'C', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL ZGEMM('N', 'C', n, n, nrhs, neg_one, bdb, ldb, b, ldb, czero, adb, lda)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    ALLOCATE(wrk(n, n), stat=alloc_stat)
    IF (alloc_stat /= 0) THEN
      info = -100
      RETURN
    END IF
    CALL ZGEMM('N', 'C', n, n, nrhs, one, b, ldb, bdb, ldb, czero, adb, lda)
    DO jj = 1, n
      DO ii = 1, n
        wrk(ii, jj) = adb(jj, ii)
      END DO
    END DO
    CALL ZTRTRS(uplo, 'N', diag, n, n, a, lda, wrk, n, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(wrk)
      RETURN
    END IF
    DO jj = 1, n
      DO ii = 1, n
        adb(ii, jj) = -dconjg(wrk(jj, ii))
      END DO
    END DO
    DEALLOCATE(wrk)
    DO jj = 1, nrhs
      DO ii = 1, n
        bdb(ii, jj) = dconjg(bdb(ii, jj))
      END DO
    END DO
    CALL ZTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO jj = 1, nrhs
      DO ii = 1, n
        bdb(ii, jj) = dconjg(bdb(ii, jj))
      END DO
    END DO
  ELSE
    CALL ZTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL ZGEMM('N', 'C', n, n, nrhs, neg_one, b, ldb, bdb, ldb, czero, adb, lda)
  END IF

  IF (diag == 'U' .OR. diag == 'u') THEN
    DO i = 1, n
      adb(i, i) = czero
    END DO
  END IF

END SUBROUTINE ZTRTRS_B
