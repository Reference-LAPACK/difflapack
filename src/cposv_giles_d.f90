!  CPOSV_D: Forward tangent for CPOSV (Hermitian SPD).
!
!  =====================================================================
SUBROUTINE CPOSV_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: info_rs

  EXTERNAL :: CPOSV, CPOTRS, CGEMM

  CALL CPOSV(uplo, n, nrhs, a, lda, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL CPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CPOSV_D
