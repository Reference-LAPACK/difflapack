!  CGETRS_B: Reverse adjoint for CGETRS (TRANS='N', 'T', or 'C'), fixed pivots.
!
!  TRANS='T' (non-conjugate transpose): for J = Re sum_ij conjg(X_ij) (Xbar)_ij with
!  A^T X = B (fixed pivots), A_bar = -conjg( (X Xbar^H) A^{-T} ), B_bar = conjg( A^{-1} conjg(Xbar) ).
!
!  =====================================================================
SUBROUTINE CGETRS_B(trans, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(lda, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0), czero = (0.0e0, 0.0e0)
  INTEGER :: i, j, ii, jj, info_rs, alloc_stat
  COMPLEX, ALLOCATABLE :: wrk(:, :)

  EXTERNAL :: CGETRS, CGEMM

  info = 0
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
    CALL CGETRS('C', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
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
    CALL CGETRS('N', n, n, a, lda, ipiv, wrk, n, info_rs)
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
    CALL CGETRS('N', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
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
    CALL CGETRS('N', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    CALL CGEMM('N', 'C', n, n, nrhs, neg_one, b, ldb, bdb, ldb, czero, adb, lda)
  END IF

END SUBROUTINE CGETRS_B
