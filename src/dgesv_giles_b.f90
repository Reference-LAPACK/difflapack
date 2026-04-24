!  DGESV_B: Reverse mode (adjoint) for DGESV after a successful primal solve.
!
!  Primal: X = A^{-1} B.  On entry, A holds LU factors from DGESV and B holds X.
!  Given a cotangent X_bar on X (Frobenius inner product with dX), the Giles (2008)
!  / OpenAD template used in SICOPOLIS-AD (Logan et al., GMD 2020, Appendix B) is
!    A^T * B_bar = X_bar   =>  B_bar := solve(A^T, X_bar)   via DGETRS('T', ...),
!    A_bar := - B_bar * X^T   (Frobenius contraction with dA yields -trace(X_bar^T A^{-1} dA X)).
!
!  On entry, BDB holds X_bar; on exit it holds B_bar (adjoint of the original RHS).
!  ADB is overwritten with A_bar (adjoint of the original matrix before factorization).
!
!  =====================================================================
SUBROUTINE DGESV_B(n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, info_rs

  EXTERNAL :: DGETRS, DGEMM

  info = 0

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0d0
    END DO
  END DO

  CALL DGETRS('T', n, nrhs, a, lda, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  CALL DGEMM('N', 'T', n, n, nrhs, -1.0d0, bdb, ldb, b, ldb, 0.0d0, adb, lda)

END SUBROUTINE DGESV_B
