!  CGTSV_B: Reverse adjoint for CGTSV (factored tridiagonal).
!
!  =====================================================================
SUBROUTINE CGTSV_B(n, nrhs, dl, ddl, d, dd, du, ddu, du2, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: dl(*), d(*), du(*), du2(*), b(ldb, *)
  COMPLEX, INTENT(OUT) :: ddl(max(1, n - 1)), dd(n), ddu(max(1, n - 1))
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, nm1, info_rs

  EXTERNAL :: CGTTRS

  info = 0
  nm1 = n - 1

  CALL CGTTRS('C', n, nrhs, dl, d, du, du2, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  DO i = 1, n
    dd(i) = (0.0e0, 0.0e0)
    DO k = 1, nrhs
      dd(i) = dd(i) - bdb(i, k)*CONJG(b(i, k))
    END DO
  END DO

  IF (nm1 >= 1) THEN
    DO j = 1, nm1
      ddl( j) = (0.0e0, 0.0e0)
      ddu( j) = (0.0e0, 0.0e0)
      DO k = 1, nrhs
        ddl( j) = ddl( j) - bdb(j + 1, k)*CONJG(b(j, k))
        ddu( j) = ddu( j) - bdb(j, k)*CONJG(b(j + 1, k))
      END DO
    END DO
  END IF

END SUBROUTINE CGTSV_B
