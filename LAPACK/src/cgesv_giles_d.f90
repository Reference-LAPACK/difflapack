!  CGESV_D: Forward-mode tangent for CGESV (complex general).
!
!  =====================================================================
SUBROUTINE CGESV_D(n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: info_rs

  EXTERNAL :: CGESV, CGETRS, CGEMM

  CALL CGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL CGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CGESV_D
