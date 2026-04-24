!  CPTSV_D: Forward tangent for CPTSV (Hermitian SPD tridiagonal, D real, E subdiagonal).
!
!  =====================================================================
SUBROUTINE CPTSV_D(n, nrhs, d, dd, e, de, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: d(*)
  COMPLEX, INTENT(INOUT) :: e(*), b(ldb, *)
  REAL, INTENT(IN) :: dd(n)
  COMPLEX, INTENT(IN) :: de(max(1, n - 1))
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, ir, info_rs

  EXTERNAL :: CPTSV, CPTTRS

  CALL CPTSV(n, nrhs, d, e, b, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO ir = 1, nrhs
    DO i = 1, n
      bd(i, ir) = bd(i, ir) - dd(i)*b(i, ir)
      IF (n > 1) THEN
        IF (i > 1) bd(i, ir) = bd(i, ir) - de( i - 1)*b(i - 1, ir)
        IF (i < n) bd(i, ir) = bd(i, ir) - CONJG(de( i))*b(i + 1, ir)
      END IF
    END DO
  END DO

  CALL CPTTRS('L', n, nrhs, d, e, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE CPTSV_D
