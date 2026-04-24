!  CGETRS_D: Forward tangent for CGETRS (TRANS='N', 'T', or 'C'), fixed pivots.
!
!  =====================================================================
SUBROUTINE CGETRS_D(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: info_rs

  EXTERNAL :: CGETRS, CGEMM

  info = 0
  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    CALL CGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    CALL CGEMM('T', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    CALL CGETRS('T', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE IF (trans == 'C' .OR. trans == 'c') THEN
    CALL CGEMM('C', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
    CALL CGETRS('C', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CGETRS_D
