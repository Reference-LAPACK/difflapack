!  ZHESV_D: Forward tangent for ZHESV (Hermitian indefinite).
!
!  =====================================================================
SUBROUTINE ZHESV_D(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: info_rs
  COMPLEX*16 :: work(64*max(1, n))

  EXTERNAL :: ZHESV, ZHETRS, ZGEMM

  info = 0
  CALL ZHESV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, 64*max(1, n), info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL ZHETRS(uplo, n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZHESV_D
