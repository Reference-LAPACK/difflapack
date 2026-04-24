!  DPTSV_BV: Vector reverse for DPTSV — per-direction DPTTRS, then tridiagonal sens.
!
!  =====================================================================
SUBROUTINE DPTSV_BV(n, nrhs, d, dd, e, ed, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: d(*), e(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: dd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: ed(ndir, max(0, n - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir, nm1, info_rs
  DOUBLE PRECISION :: btmp(ldb, nrhs)

  EXTERNAL :: DPTTRS

  info = 0
  nm1 = n - 1

  DO idir = 1, ndir
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL DPTTRS(n, nrhs, d, e, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO k = 1, nrhs
      DO i = 1, n
        bdb(idir, i, k) = btmp(i, k)
      END DO
    END DO

    DO i = 1, n
      dd(idir, i) = 0.0d0
      DO k = 1, nrhs
        dd(idir, i) = dd(idir, i) - btmp(i, k)*b(i, k)
      END DO
    END DO
    IF (nm1 >= 1) THEN
      DO j = 1, nm1
        ed(idir, j) = 0.0d0
        DO k = 1, nrhs
          ed(idir, j) = ed(idir, j) - btmp(j, k)*b(j + 1, k) - btmp(j + 1, k)*b(j, k)
        END DO
      END DO
    END IF
  END DO

END SUBROUTINE DPTSV_BV
