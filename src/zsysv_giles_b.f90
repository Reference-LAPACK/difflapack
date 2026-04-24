!  ZSYSV_B: Reverse adjoint for ZSYSV (complex symmetric A_bar).
!  For J = Re sum conj(X)*Xbar, cotangents use A^{-H}; if A = A^T then
!  A^H = conj(A) and A^{-H} G = conj( A^{-1} conj(G) ); ZSYTRS applies A^{-1}.
!
!  =====================================================================
SUBROUTINE ZSYSV_B(uplo, n, nrhs, a, adb, lda, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: adb(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k

  EXTERNAL :: ZSYTRS

  info = 0

  DO j = 1, nrhs
    DO i = 1, n
      bdb(i, j) = DCONJG(bdb(i, j))
    END DO
  END DO

  CALL ZSYTRS(uplo, n, nrhs, a, lda, ipiv, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO j = 1, nrhs
    DO i = 1, n
      bdb(i, j) = DCONJG(bdb(i, j))
    END DO
  END DO

  DO j = 1, n
    DO i = 1, n
      adb(i, j) = (0.0d0, 0.0d0)
      DO k = 1, nrhs
        adb(i, j) = adb(i, j) + bdb(i, k) * DCONJG(b(j, k)) + bdb(j, k) * DCONJG(b(i, k))
      END DO
      adb(i, j) = -0.5d0 * adb(i, j)
    END DO
  END DO

END SUBROUTINE ZSYSV_B
