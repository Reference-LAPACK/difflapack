!  DGTSV_BV: Vector reverse for DGTSV — per-direction DGTTRS('T'), then tridiagonal sens.
!
!  =====================================================================
SUBROUTINE DGTSV_BV(n, nrhs, dl, ddl, d, dd, du, ddu, du2, ipiv, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(IN) :: ipiv(*)
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: dl(*), d(*), du(*), du2(*), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: ddl(ndir, max(1, n - 1)), dd(ndir, n), ddu(ndir, max(1, n - 1))
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  INTEGER :: i, j, k, idir, nm1, info_rs
  DOUBLE PRECISION, ALLOCATABLE :: btmp(:, :)

  EXTERNAL :: DGTTRS

  info = 0
  nm1 = n - 1

  DO idir = 1, ndir
    ALLOCATE(btmp(ldb, nrhs))
    DO k = 1, nrhs
      DO i = 1, n
        btmp(i, k) = bdb(idir, i, k)
      END DO
    END DO
    CALL DGTTRS('T', n, nrhs, dl, d, du, du2, ipiv, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      DEALLOCATE(btmp)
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
        ddl(idir, j) = 0.0d0
        ddu(idir, j) = 0.0d0
        DO k = 1, nrhs
          ddl(idir, j) = ddl(idir, j) - btmp(j + 1, k)*b(j, k)
          ddu(idir, j) = ddu(idir, j) - btmp(j, k)*b(j + 1, k)
        END DO
      END DO
    END IF
    DEALLOCATE(btmp)
  END DO

END SUBROUTINE DGTSV_BV
