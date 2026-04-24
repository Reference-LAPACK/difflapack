!  DPOTRS_D: Forward tangent for DPOTRS after DPOTRF (SPD, UPLO='L' or 'U').
!
!  A holds Cholesky factor, B holds X.  dX = A^{-1}(dB - dA X) via DPOTRS.
!
!  =====================================================================
SUBROUTINE DPOTRS_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: b(ldb, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: DPOTRS, DGEMM

  info = 0

  CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad, lda, b, ldb, 1.0d0, bd, ldb)
  CALL DPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DPOTRS_D
