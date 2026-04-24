!  DPOSV_B: Reverse (adjoint) for DPOSV after a successful primal solve.
!
!  Primal overwrites A with Cholesky factor L (UPLO='L') and B with X = A^{-1} B.
!  Cotangent X_bar is supplied in BDB on entry.  Then B_bar = A^{-1} X_bar (one DPOTRS),
!  and the symmetric matrix adjoint is A_bar = -sym(B_bar X^T).
!
!  ADB is returned as a full symmetric matrix (both triangles); callers comparing to FD with
!  symmetric tangents should contract with symmetric A_dir.
!
!  =====================================================================
SUBROUTINE DPOSV_B(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k

  EXTERNAL :: DPOTRS

  info = 0

  CALL DPOTRS(uplo, n, nrhs, a, lda, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = 0.0d0
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k)*b(j, k) + bdb(j, k)*b(i, k)
      END DO
      adb(i, j) = -0.5d0 * adb(i, j)
    END DO
  END DO

END SUBROUTINE DPOSV_B
