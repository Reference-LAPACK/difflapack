!  DPTSV_DV: Vector forward for DPTSV — one primal DPTSV, DPTTRS per direction.
!
!  =====================================================================
SUBROUTINE DPTSV_DV(n, nrhs, d, dd, e, de, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(IN) :: dd(ndir, n), de(ndir, max(1, n - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, i, ir, info_rs
  DOUBLE PRECISION :: btmp(ldb, nrhs)

  EXTERNAL :: DPTSV, DPTTRS

  CALL DPTSV(n, nrhs, d, e, b, ldb, info)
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
    CALL DPTTRS(n, nrhs, d, e, btmp, ldb, info_rs)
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

END SUBROUTINE DPTSV_DV
