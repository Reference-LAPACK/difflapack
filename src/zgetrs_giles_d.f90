!  ZGETRS_D: Forward tangent for ZGETRS (TRANS='N', 'T', or 'C'), fixed pivots.
!
!  =====================================================================
SUBROUTINE ZGETRS_D(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: info_rs

  EXTERNAL :: ZGETRS, ZGEMM

  info = 0
  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    CALL ZGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    CALL ZGEMM('T', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    CALL ZGETRS('T', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE IF (trans == 'C' .OR. trans == 'c') THEN
    CALL ZGEMM('C', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    CALL ZGETRS('C', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZGETRS_D
