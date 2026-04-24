!  SGESV_D: Forward-mode tangent for SGESV (implicit / matrix-calculus solve).
!
!  Primal: A X = B.  SGESV overwrites A with its LU factors and B with X.
!
!  For one tangent direction, differentiating A X = B gives
!    A dX + dA X = dB  =>  dX = A^{-1} (dB - dA X).
!  After the primal SGESV, the same LU factors solve this system via SGETRS;
!  see Hückelheim & Hovland, "Differentiating Through Linear Solvers",
!  arXiv:2404.17039, Sec. 2 (forward mode).
!
!  Arguments match SGESV with tangents:
!    AD(lda, n)     input only: dA for this direction
!    BD(ldb, nrhs)  on entry dB, on exit dX
!
!  =====================================================================
SUBROUTINE SGESV_D(n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  REAL, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: SGESV, SGETRS, SGEMM

  CALL SGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
  CALL SGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SGESV_D
