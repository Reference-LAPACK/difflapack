!  ZTRTRS_D: Forward tangent for ZTRTRS (DIAG='N' or 'U'; TRANS='N', 'T', or 'C').
!
!  =====================================================================
SUBROUTINE ZTRTRS_D(uplo, trans, diag, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  DOUBLE COMPLEX, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: info_rs
  DOUBLE COMPLEX, ALLOCATABLE :: adw(:, :)
  INTEGER :: i

  EXTERNAL :: ZTRTRS, ZGEMM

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
        adw(i, i) = (0.0d0, 0.0d0)
      END DO
      CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    END IF
    CALL ZTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = (0.0d0, 0.0d0)
      END DO
      CALL ZGEMM('T', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL ZGEMM('T', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    END IF
    CALL ZTRTRS(uplo, 'T', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE IF (trans == 'C' .OR. trans == 'c') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = (0.0d0, 0.0d0)
      END DO
      CALL ZGEMM('C', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL ZGEMM('C', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    END IF
    CALL ZTRTRS(uplo, 'C', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZTRTRS_D
