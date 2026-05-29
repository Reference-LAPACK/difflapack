!  ZPTSV_B: Reverse adjoint for ZPTSV (D real diagonal, E sub/super via conjugate pair).
!
!  =====================================================================
SUBROUTINE ZPTSV_B(n, nrhs, d, dd, e, ed, b, bdb, ldb, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: d(*)
  COMPLEX*16, INTENT(IN) :: e(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: dd(n)
  COMPLEX*16, INTENT(OUT) :: ed(max(1, n - 1))
  COMPLEX*16, INTENT(INOUT) :: bdb(ldb, *)

  INTEGER :: i, j, k, nm1

  EXTERNAL :: ZPTTRS

  info = 0
  nm1 = n - 1

  CALL ZPTTRS('L', n, nrhs, d, e, bdb, ldb, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  DO i = 1, n
    dd(i) = 0.0d0
    DO k = 1, nrhs
      dd(i) = dd(i) - DBLE(DCONJG(bdb(i, k))*b(i, k))
    END DO
  END DO

  IF (nm1 >= 1) THEN
    DO j = 1, nm1
      ed(j) = (0.0d0, 0.0d0)
      DO k = 1, nrhs
        ed(j) = ed(j) - bdb(j + 1, k)*DCONJG(b(j, k)) - DCONJG(bdb(j, k))*b(j + 1, k)
      END DO
    END DO
  END IF

END SUBROUTINE ZPTSV_B
