!  SPOSV_D: Forward-mode tangent for SPOSV (SPD solve, implicit linearization).
!
!  Primal: A X = B with A symmetric positive definite. SPOSV overwrites the triangle of A
!  with the Cholesky factor and B with X.
!
!  Same algebra as SGESV_D: dX = A^{-1} (dB - dA X), applied with SPOTRS on the stored factor.
!  AD may be a full n-by-n tangent; only the triangle used by UPLO participates in GEMM the
!  same way as a dense perturbation in the Frobenius inner product with the symmetric Jacobian.
!
!  =====================================================================
SUBROUTINE SPOSV_D(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: SPOSV, SPOTRS, SGEMM

  CALL SPOSV(uplo, n, nrhs, a, lda, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
  CALL SPOTRS(uplo, n, nrhs, a, lda, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SPOSV_D
