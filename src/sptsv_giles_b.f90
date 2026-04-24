!  SPTSV_B: Reverse adjoint for SPTSV after a successful primal solve.
!
!  D and E contain the L*D*L^T factor; B holds X.  Cotangent X_bar in BDB on entry.
!  B_bar = T^{-1} X_bar via SPTTRS.  Diagonal/off-diagonal sensitivities:
!    dd(i) = - sum_k B_bar(i,k) * X(i,k)
!    de( j) = - sum_k ( B_bar(j,k)*X(j+1,k) + B_bar(j+1,k)*X(j,k) )
!
!  =====================================================================
SUBROUTINE SPTSV_B(n, nrhs, d, dd, e, ed, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: d(*), e(*), b(ldb, *)
  REAL, INTENT(OUT) :: dd(n), ed(max(1, n - 1))
  REAL, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, nm1

  EXTERNAL :: SPTTRS

  info = 0
  nm1 = n - 1

  CALL SPTTRS(n, nrhs, d, e, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO i = 1, n
    dd(i) = 0.0e0
    DO k = 1, nrhs
      dd(i) = dd(i) - bdb(i, k)*b(i, k)
    END DO
  END DO

  IF (nm1 >= 1) THEN
    DO j = 1, nm1
      ed(j) = 0.0e0
      DO k = 1, nrhs
        ed(j) = ed(j) - bdb(j, k)*b(j + 1, k) - bdb(j + 1, k)*b(j, k)
      END DO
    END DO
  END IF

END SUBROUTINE SPTSV_B
