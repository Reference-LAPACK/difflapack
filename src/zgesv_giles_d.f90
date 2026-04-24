!  ZGESV_D: Forward-mode tangent for ZGESV (complex general).
!
!  =====================================================================
SUBROUTINE ZGESV_D(n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: info_rs

  EXTERNAL :: ZGESV, ZGETRS, ZGEMM

  CALL ZGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL ZGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZGESV_D
