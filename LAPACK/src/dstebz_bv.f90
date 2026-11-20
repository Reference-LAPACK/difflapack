! DSTEBZ_BV
SUBROUTINE DSTEBZ_BV(range, order, n, vl, vu, il, iu, abstol, d, e, dd, ed, m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: range, order
  INTEGER, INTENT(IN) :: n, il, iu, ndir
  INTEGER, INTENT(OUT) :: m, nsplit, info
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  DOUBLE PRECISION, INTENT(IN) :: d(n), e(*)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: dd(ndir, n), ed(ndir, n), w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  INTEGER, INTENT(INOUT) :: iblock(*), isplit(*), iwork(*)
  DOUBLE PRECISION, ALLOCATABLE :: z(:, :), zd(:, :, :), ad(:, :), abar(:, :), wstein(:), dw(:), ew(:)
  INTEGER, ALLOCATABLE :: ifail(:), iwork_stein(:)
  INTEGER :: i, j, idir, info_stein, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)
  EXTERNAL :: DSTEBZ, DSTEIN, DSYMM_EIG_REVERSE_CORE

  info = 0
  m = 0
  nsplit = 0
  IF (n <= 0) RETURN

  ALLOCATE(dw(n), ew(MAX(1, n - 1)))
  DO i = 1, n
    dw(i) = d(i)
  END DO
  IF (n > 1) THEN
    DO i = 1, n - 1
      ew(i) = e(i)
    END DO
  END IF
  CALL DSTEBZ(range, order, n, vl, vu, il, iu, abstol, dw, ew, m, nsplit, w, iblock, isplit, work, iwork, info)
  DEALLOCATE(dw, ew)
  IF (info /= 0 .OR. m == 0) RETURN
  IF (m /= n) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(z(n, n), zd(ndir, n, n), ad(n, n), abar(n, n), ifail(n), iwork_stein(n), wstein(5*n))
  CALL DSTEIN(n, d, e, n, w, iblock, isplit, z, n, wstein, iwork_stein, ifail, info_stein)
  IF (info_stein /= 0) THEN
    info = info_stein
    DEALLOCATE(z, zd, ad, abar, ifail, iwork_stein, wstein)
    RETURN
  END IF
  zd = 0.0D0

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(n, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:n, 1:n) = zd(idir, 1:n, 1:n)
    CALL DSYMM_EIG_REVERSE_CORE(n, 'L', w, wd_tmp, z, zd_tmp, n, ad, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(z, zd, ad, abar, ifail, iwork_stein, wstein, wd_tmp, zd_tmp)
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
  DEALLOCATE(z, zd, ad, abar, ifail, iwork_stein, wstein)
END SUBROUTINE DSTEBZ_BV
