!  CPTSV_BV: Vector reverse for CPTSV — per-direction CPTTRS, then D/E sens.
!
!  =====================================================================
SUBROUTINE CPTSV_BV(n, nrhs, d, dd, e, ed, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: d(*)
  COMPLEX, INTENT(IN) :: e(*), b(ldb, *)
  REAL, INTENT(OUT) :: dd(ndir, n)
  COMPLEX, INTENT(OUT) :: ed(ndir, max(0, n - 1))
  COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir, nm1, info_rs
  COMPLEX :: btmp(ldb, nrhs)

  EXTERNAL :: CPTTRS

  info = 0
  nm1 = n - 1

  DO idir = 1, ndir
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL CPTTRS('L', n, nrhs, d, e, btmp, ldb, info_rs)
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
      dd(idir, i) = 0.0e0
      DO k = 1, nrhs
        dd(idir, i) = dd(idir, i) - REAL(CONJG(btmp(i, k))*b(i, k))
      END DO
    END DO
    IF (nm1 >= 1) THEN
      DO j = 1, nm1
        ed(idir, j) = (0.0e0, 0.0e0)
        DO k = 1, nrhs
          ed(idir, j) = ed(idir, j) - btmp(j + 1, k)*CONJG(b(j, k)) - CONJG(btmp(j, k))*b(j + 1, k)
        END DO
      END DO
    END IF
  END DO

END SUBROUTINE CPTSV_BV
