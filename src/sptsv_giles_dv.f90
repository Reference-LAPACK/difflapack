!  SPTSV_DV: Vector forward for SPTSV — one primal SPTSV, SPTTRS per direction.
!
!  =====================================================================
SUBROUTINE SPTSV_DV(n, nrhs, d, dd, e, de, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: d(*), e(*), b(ldb, *)
  REAL, INTENT(IN) :: dd(ndir, n), de(max(1, n - 1), ndir)
  REAL, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, i, ir, info_rs
  REAL :: btmp(ldb, nrhs)

  EXTERNAL :: SPTSV, SPTTRS

  CALL SPTSV(n, nrhs, d, e, b, ldb, info)
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = bd(idir, i, ir)
      END DO
    END DO
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = btmp(i, ir) - dd(idir, i)*b(i, ir)
        IF (n > 1) THEN
          IF (i > 1) btmp(i, ir) = btmp(i, ir) - de(idir, i - 1)*b(i - 1, ir)
          IF (i < n) btmp(i, ir) = btmp(i, ir) - de(idir, i)*b(i + 1, ir)
        END IF
      END DO
    END DO
    CALL SPTTRS(n, nrhs, d, e, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO ir = 1, nrhs
      DO i = 1, n
        bd(idir, i, ir) = btmp(i, ir)
      END DO
    END DO
  END DO

END SUBROUTINE SPTSV_DV
