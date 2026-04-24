SUBROUTINE DSTEBZ_B(range, order, n, vl, vu, il, iu, abstol, d, dd, e, ed, m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: range, order
  INTEGER, INTENT(IN) :: n, il, iu
  INTEGER, INTENT(OUT) :: m, nsplit, info
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: dd(*), ed(*), w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  INTEGER, INTENT(INOUT) :: iblock(*), isplit(*), iwork(*)
  DOUBLE PRECISION, ALLOCATABLE :: z(:, :), zd(:, :), ad(:, :), abar(:, :), wstein(:)
  INTEGER, ALLOCATABLE :: ifail(:), iwork_stein(:)
  INTEGER :: i, j, info_stein, info_core
  EXTERNAL :: DSTEBZ, DSTEIN, DSYMM_EIG_GILES_REVERSE_CORE

  info = 0
  m = 0
  nsplit = 0
  IF (n <= 0) RETURN

  CALL DSTEBZ(range, order, n, vl, vu, il, iu, abstol, d, e, m, nsplit, w, iblock, isplit, work, iwork, info)
  IF (info /= 0 .OR. m == 0) RETURN
  IF (m /= n) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(z(n, n), zd(n, n), ad(n, n), abar(n, n), ifail(n), iwork_stein(n), wstein(5*n))
  CALL DSTEIN(n, d, e, n, w, iblock, isplit, z, n, wstein, iwork_stein, ifail, info_stein)
  IF (info_stein /= 0) THEN
    info = info_stein
    DEALLOCATE(z, zd, ad, abar, ifail, iwork_stein, wstein)
    RETURN
  END IF
  zd = 0.0D0

  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, 'L', w, wd, z, zd, n, ad, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(z, zd, ad, abar, ifail, iwork_stein, wstein)
    RETURN
  END IF

  abar = 0.0D0
  DO j = 1, n
    DO i = j, n
      IF (i == j) THEN
        abar(i, j) = ad(i, j)
      ELSE
        abar(i, j) = 0.5D0 * ad(i, j)
      END IF
      abar(j, i) = abar(i, j)
    END DO
  END DO
  DO i = 1, n
    dd(i) = abar(i, i)
  END DO
  IF (n > 1) THEN
    DO i = 1, n - 1
      ed(i) = 2.0D0 * abar(i + 1, i)
    END DO
  END IF

  DEALLOCATE(z, zd, ad, abar, ifail, iwork_stein, wstein)
END SUBROUTINE DSTEBZ_B

