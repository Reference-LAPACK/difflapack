! DSTERF_BV
SUBROUTINE DSTERF_BV(n, d, dd, e, ed, w, wd, work, workd, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: dd(ndir, n), ed(ndir, n), w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, ALLOCATABLE :: dloc(:), eloc(:), z(:, :), zd(:, :, :), ad(:, :), abar(:, :), wk(:)
  INTEGER :: i, j, idir, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)
  EXTERNAL :: DSTEQR, DSYMM_EIG_REVERSE_CORE

  info = 0
  IF (n <= 0) RETURN

  ALLOCATE(dloc(n), eloc(MAX(1, n - 1)), z(n, n), zd(ndir, n, n), ad(n, n), abar(n, n), wk(MAX(1, 2 * n - 2)))
  DO i = 1, n
    dloc(i) = d(i)
    z(i, :) = 0.0D0
    z(i, i) = 1.0D0
  END DO
  IF (n > 1) THEN
    DO i = 1, n - 1
      eloc(i) = e(i)
    END DO
  END IF

  CALL DSTEQR('I', n, dloc, eloc, z, n, wk, info)
  IF (info /= 0) THEN
    DEALLOCATE(dloc, eloc, z, zd, ad, abar, wk)
    RETURN
  END IF
  w(1:n) = dloc(1:n)
  zd = 0.0D0

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(n, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:n, 1:n) = zd(idir, 1:n, 1:n)
    CALL DSYMM_EIG_REVERSE_CORE(n, 'L', w, wd_tmp, z, zd_tmp, n, ad, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(dloc, eloc, z, zd, ad, abar, wk, wd_tmp, zd_tmp)
      RETURN
    END IF
    abar = 0.0D0
    DO j = 1, n
      DO i = j, n
        IF (i == j) THEN
          abar(i, j) = ad(j, i)
        ELSE
          abar(i, j) = 0.5D0 * ad(j, i)
        END IF
        abar(j, i) = abar(i, j)
      END DO
    END DO
    DO i = 1, n
      dd(idir, i) = abar(i, i)
    END DO
    IF (n > 1) THEN
      DO i = 1, n - 1
        ed(idir, i) = 2.0D0 * abar(i + 1, i)
      END DO
    END IF
  END DO
  DEALLOCATE(wd_tmp, zd_tmp)
  DEALLOCATE(dloc, eloc, z, zd, ad, abar, wk)
END SUBROUTINE DSTERF_BV
