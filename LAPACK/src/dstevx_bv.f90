! DSTEVX_BV: batch reverse. Primal DSTEVX once on (d,e); outputs dd(idir, :, :), ed(idir, :, :).
SUBROUTINE DSTEVX_BV(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, dd, ed, work, workd, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: n, il, iu, ldz, ndir
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: d(n), e(*)
  DOUBLE PRECISION, INTENT(OUT) :: dd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: ed(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n), zd(ndir, ldz, n)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSTEVX, DSYMM_EIG_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: ad(:, :), abar(:, :), dw(:), ew(:)
  INTEGER :: i, j, idir, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)

  info = 0; m = 0
  IF (n < 1) RETURN
  IF (.NOT. LSAME(jobz, 'V')) THEN; info = -1; RETURN; END IF
  IF (.NOT. LSAME(range, 'A')) THEN; info = -2; RETURN; END IF

  ALLOCATE(dw(n), ew(MAX(1, n - 1)))
  DO i = 1, n
    dw(i) = d(i)
  END DO
  IF (n > 1) THEN
    DO i = 1, n - 1
      ew(i) = e(i)
    END DO
  END IF
  CALL DSTEVX(jobz, range, n, dw, ew, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info)
  DEALLOCATE(dw, ew)
  IF (info /= 0) RETURN
  IF (m /= n) THEN; info = -3; RETURN; END IF

  ALLOCATE(ad(n, n), abar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL DSYMM_EIG_REVERSE_CORE(n, 'L', w, wd_tmp, z, zd_tmp, ldz, ad, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ad, abar, wd_tmp, zd_tmp)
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
  DEALLOCATE(ad, abar)
END SUBROUTINE DSTEVX_BV
