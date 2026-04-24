!  CPOTRS_D: Forward tangent for CPOTRS after CPOTRF (HPD).
!
!  =====================================================================
SUBROUTINE CPOTRS_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: info_rs

  EXTERNAL :: CPOTRS, CGEMM

  info = 0

  CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL CPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CPOTRS_D
