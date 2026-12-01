!  CTRTRS_D: Forward tangent for CTRTRS (DIAG='N' or 'U'; TRANS='N', 'T', or 'C').
!
!  =====================================================================
SUBROUTINE CTRTRS_D(uplo, trans, diag, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: info_rs
  COMPLEX, ALLOCATABLE :: adw(:, :)
  INTEGER :: i

  EXTERNAL :: CTRTRS, CGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF

  IF (trans == 'N' .OR. trans == 'n') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = (0.0e0, 0.0e0)
      END DO
      CALL CGEMM('N', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    END IF
    CALL CTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = (0.0e0, 0.0e0)
      END DO
      CALL CGEMM('T', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL CGEMM('T', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    END IF
    CALL CTRTRS(uplo, 'T', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE IF (trans == 'C' .OR. trans == 'c') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = (0.0e0, 0.0e0)
      END DO
      CALL CGEMM('C', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL CGEMM('C', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    END IF
    CALL CTRTRS(uplo, 'C', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CTRTRS_D
