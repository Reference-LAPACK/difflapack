! DSTEIN_BV
SUBROUTINE DSTEIN_BV(n, d, dd, e, ed, m, w, iblock, isplit, z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, m, ldz, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: iblock(*), isplit(*)
  INTEGER, INTENT(OUT) :: ifail(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(IN) :: d(*), e(*), w(*)
  DOUBLE PRECISION, INTENT(OUT) :: dd(ndir, n), ed(ndir, n), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, ldz, n)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, ALLOCATABLE :: ad(:, :), abar(:, :), wd0(:)
  INTEGER :: i, j, idir, info_core
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)
  EXTERNAL :: DSTEIN, DSYMM_EIG_REVERSE_CORE

  info = 0
  IF (n <= 0) RETURN
  CALL DSTEIN(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(ad(n, n), abar(n, n), wd0(n))
  wd0 = 0.0D0
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL DSYMM_EIG_REVERSE_CORE(n, 'L', w, wd0, z, zd_tmp, ldz, ad, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ad, abar, wd0, zd_tmp)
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
  DEALLOCATE(zd_tmp)
  DEALLOCATE(ad, abar, wd0)
END SUBROUTINE DSTEIN_BV
