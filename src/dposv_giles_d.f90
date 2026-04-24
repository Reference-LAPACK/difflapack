!  DPOSV_D: Forward-mode tangent for DPOSV (SPD solve, implicit linearization).
!
!  Primal: A X = B with A symmetric positive definite. DPOSV overwrites the triangle of A
!  with the Cholesky factor and B with X.
!
!  Same algebra as DGESV_D: dX = A^{-1} (dB - dA X), applied with DPOTRS on the stored factor.
!  AD may be a full n-by-n tangent; only the triangle used by UPLO participates in GEMM the
!  same way as a dense perturbation in the Frobenius inner product with the symmetric Jacobian.
!
!  =====================================================================
SUBROUTINE DPOSV_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: DPOSV, DPOTRS, DGEMM

  CALL DPOSV(uplo, n, nrhs, a, lda, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad, lda, b, ldb, 1.0d0, bd, ldb)
  CALL DPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DPOSV_D
