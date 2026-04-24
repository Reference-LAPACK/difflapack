!  ZGTSV_D: Forward tangent for ZGTSV (complex tridiagonal, ZGTTRF + ZGTTRS layout).
!
!  =====================================================================
SUBROUTINE ZGTSV_D(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(n)
  COMPLEX*16, INTENT(INOUT) :: dl(*), d(*), du(*), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: du2(max(1, n - 2))
  COMPLEX*16, INTENT(IN) :: dldl(max(1, n - 1)), dd(n), dudu(max(1, n - 1))
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, ir, info_rs

  EXTERNAL :: ZGTTRF, ZGTTRS

  CALL ZGTTRF(n, dl, d, du, du2, ipiv, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL ZGTTRS('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  DO ir = 1, nrhs
    DO i = 1, n
      bd(i, ir) = bd(i, ir) - dd(i)*b(i, ir)
      IF (n > 1) THEN
        IF (i > 1) bd(i, ir) = bd(i, ir) - dldl( i - 1)*b(i - 1, ir)
        IF (i < n) bd(i, ir) = bd(i, ir) - dudu( i)*b(i + 1, ir)
      END IF
    END DO
  END DO

  CALL ZGTTRS('N', n, nrhs, dl, d, du, du2, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZGTSV_D
