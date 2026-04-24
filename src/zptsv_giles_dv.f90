!  ZPTSV_DV: Vector forward for ZPTSV — D real*8, E complex*16 Hermitian (see ZPTSV_D).
!
!  =====================================================================
SUBROUTINE ZPTSV_DV(n, nrhs, d, dd, e, de, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: d(*)
  COMPLEX*16, INTENT(INOUT) :: e(*), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: dd(ndir, n)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(IN) :: de(ndir, max(1, n - 1))
  COMPLEX*16, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, i, ir, info_rs
  COMPLEX*16 :: btmp(ldb, nrhs)

  EXTERNAL :: ZPTSV, ZPTTRS

  CALL ZPTSV(n, nrhs, d, e, b, ldb, info)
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
          IF (i < n) btmp(i, ir) = btmp(i, ir) - DCONJG(de(idir, i))*b(i + 1, ir)
        END IF
      END DO
    END DO
    CALL ZPTTRS('L', n, nrhs, d, e, btmp, ldb, info_rs)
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

END SUBROUTINE ZPTSV_DV
