!  ZGTSV_B: Reverse adjoint for ZGTSV (factored tridiagonal).
!
!  =====================================================================
SUBROUTINE ZGTSV_B(n, nrhs, dl, ddl, d, dd, du, ddu, du2, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: dl(*), d(*), du(*), du2(*), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: ddl(max(1, n - 1)), dd(n), ddu(max(1, n - 1))
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, nm1, info_rs

  EXTERNAL :: ZGTTRS

  info = 0
  nm1 = n - 1

  CALL ZGTTRS('C', n, nrhs, dl, d, du, du2, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  DO i = 1, n
    dd(i) = (0.0d0, 0.0d0)
    DO k = 1, nrhs
      dd(i) = dd(i) - bdb(i, k)*DCONJG(b(i, k))
    END DO
  END DO

  IF (nm1 >= 1) THEN
    DO j = 1, nm1
      ddl( j) = (0.0d0, 0.0d0)
      ddu( j) = (0.0d0, 0.0d0)
      DO k = 1, nrhs
        ddl( j) = ddl( j) - bdb(j + 1, k)*DCONJG(b(j, k))
        ddu( j) = ddu( j) - bdb(j, k)*DCONJG(b(j + 1, k))
      END DO
    END DO
  END IF

END SUBROUTINE ZGTSV_B
