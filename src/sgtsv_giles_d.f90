!  SGTSV_D: Forward tangent for tridiagonal solve A X = B (SGTSV storage).
!
!  Primal uses SGTTRF + SGTTRS so the factorization matches SGTTRS (SGTSV alone leaves
!  a different LU layout than SGTTRS).  Tangent: A dX = dB - dA X with the same factors.
!
!  DU2 and IPIV are outputs of SGTTRF and must be passed unchanged to SGTSV_B / SGTSV_BV
!  together with the factored DL, D, DU.
!
!  Storage: DL(i) = A(i+1,i), D(i) = A(i,i), DU(i) = A(i,i+1), i = 1..n-1 for DL,DU.
!
!  =====================================================================
SUBROUTINE SGTSV_D(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(n)
  REAL, INTENT(INOUT) :: dl(*), d(*), du(*), b(ldb, *)
  REAL, INTENT(OUT) :: du2(max(1, n - 2))
  REAL, INTENT(IN) :: dldl(max(1, n - 1)), dd(n), dudu(max(1, n - 1))
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: i, ir, info_rs

  EXTERNAL :: SGTTRF, SGTTRS

  CALL SGTTRF(n, dl, d, du, du2, ipiv, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL SGTTRS('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, info_rs)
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

  CALL SGTTRS('N', n, nrhs, dl, d, du, du2, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SGTSV_D
