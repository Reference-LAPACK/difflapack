!  DPTSV_D: Forward tangent for DPTSV (SPD tridiagonal).
!
!  After DPTSV, D and E hold the L*D*L^T factor.  Tangent dX solves T dX = dB - dT * X
!  with the same factorization via DPTTRS.
!
!  =====================================================================
SUBROUTINE DPTSV_D(n, nrhs, d, dd, e, de, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: dd(n), de(max(1, n - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, ir, info_rs

  EXTERNAL :: DPTSV, DPTTRS

  CALL DPTSV(n, nrhs, d, e, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    DO i = 1, n
      bd(i, ir) = bd(i, ir) - dd(i)*b(i, ir)
      IF (n > 1) THEN
        IF (i > 1) bd(i, ir) = bd(i, ir) - de( i - 1)*b(i - 1, ir)
        IF (i < n) bd(i, ir) = bd(i, ir) - de( i)*b(i + 1, ir)
      END IF
    END DO
  END DO

  CALL DPTTRS(n, nrhs, d, e, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DPTSV_D
