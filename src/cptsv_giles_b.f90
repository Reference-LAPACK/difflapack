!  CPTSV_B: Reverse adjoint for CPTSV (D real diagonal, E sub/super via conjugate pair).
!
!  =====================================================================
SUBROUTINE CPTSV_B(n, nrhs, d, dd, e, ed, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: d(*)
  COMPLEX, INTENT(IN) :: e(*), b(ldb, *)
  REAL, INTENT(OUT) :: dd(n)
  COMPLEX, INTENT(OUT) :: ed(max(1, n - 1))
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, nm1

  EXTERNAL :: CPTTRS

  info = 0
  nm1 = n - 1

  CALL CPTTRS('L', n, nrhs, d, e, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO i = 1, n
    dd(i) = 0.0e0
    DO k = 1, nrhs
      dd(i) = dd(i) - REAL(CONJG(bdb(i, k))*b(i, k))
    END DO
  END DO

  IF (nm1 >= 1) THEN
    DO j = 1, nm1
      ed(j) = (0.0e0, 0.0e0)
      DO k = 1, nrhs
        ed(j) = ed(j) - bdb(j + 1, k)*CONJG(b(j, k)) - CONJG(bdb(j, k))*b(j + 1, k)
      END DO
    END DO
  END IF

END SUBROUTINE CPTSV_B
