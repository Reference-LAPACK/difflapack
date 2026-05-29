!  DGESV_D: Forward-mode tangent for DGESV (implicit / matrix-calculus solve).
!
!  Primal: A X = B.  DGESV overwrites A with its LU factors and B with X.
!
!  For one tangent direction, differentiating A X = B gives
!    A dX + dA X = dB  =>  dX = A^{-1} (dB - dA X).
!  After the primal DGESV, the same LU factors solve this system via DGETRS;
!  see Hückelheim & Hovland, "Differentiating Through Linear Solvers",
!  arXiv:2404.17039, Sec. 2 (forward mode).
!
!  Arguments match DGESV with tangents:
!    AD(lda, n)     input only: dA for this direction
!    BD(ldb, nrhs)  on entry dB, on exit dX
!
!  =====================================================================
SUBROUTINE DGESV_D(n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: DGESV, DGETRS, DGEMM

  CALL DGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad, lda, b, ldb, 1.0d0, bd, ldb)
  CALL DGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DGESV_D
