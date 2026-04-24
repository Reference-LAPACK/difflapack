!  ZPOTRS_D: Forward tangent for ZPOTRS after ZPOTRF (HPD).
!
!  =====================================================================
SUBROUTINE ZPOTRS_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: info_rs

  EXTERNAL :: ZPOTRS, ZGEMM

  info = 0

  CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL ZPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZPOTRS_D
