!  SPOTRS_D: Forward tangent for SPOTRS after SPOTRF (SPD).
!
!  =====================================================================
SUBROUTINE SPOTRS_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(IN) :: b(ldb, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: SPOTRS, SGEMM

  info = 0

  CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
  CALL SPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SPOTRS_D
