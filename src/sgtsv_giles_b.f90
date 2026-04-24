!  SGTSV_B: Reverse adjoint after SGTTRF + SGTTRS primal (DU2, IPIV from SGTTRF).
!
!  B holds X; BDB holds X_bar on entry, B_bar on exit.  Cotangents for original tridiagonal:
!    ddl( j) = - sum_k B_bar(j+1,k) * X(j,k)
!    DD(i)  = - sum_k B_bar(i,k)   * X(i,k)
!    ddu( j) = - sum_k B_bar(j,k)   * X(j+1,k)
!
!  =====================================================================
SUBROUTINE SGTSV_B(n, nrhs, dl, ddl, d, dd, du, ddu, du2, ipiv, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: dl(*), d(*), du(*), du2(*), b(ldb, *)
  REAL, INTENT(OUT) :: ddl(max(1, n - 1)), dd(n), ddu(max(1, n - 1))
  REAL, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, nm1, info_rs

  EXTERNAL :: SGTTRS

  info = 0
  nm1 = n - 1

  CALL SGTTRS('T', n, nrhs, dl, d, du, du2, ipiv, bdb, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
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
      ddl( j) = 0.0e0
      ddu( j) = 0.0e0
      DO k = 1, nrhs
        ddl( j) = ddl( j) - bdb(j + 1, k)*b(j, k)
        ddu( j) = ddu( j) - bdb(j, k)*b(j + 1, k)
      END DO
    END DO
  END IF

END SUBROUTINE SGTSV_B
