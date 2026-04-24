SUBROUTINE DSTEIN_B(n, d, dd, e, ed, m, w, iblock, isplit, z, zd, ldz, work, workd, iwork, ifail, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, m, ldz
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: iblock(*), isplit(*)
  INTEGER, INTENT(OUT) :: ifail(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(IN) :: d(*), e(*), w(*), zd(ldz, *)
  DOUBLE PRECISION, INTENT(OUT) :: dd(*), ed(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)

  DOUBLE PRECISION, ALLOCATABLE :: ad(:, :), abar(:, :), wd0(:)
  INTEGER :: i, j, info_core
  EXTERNAL :: DSTEIN, DSYMM_EIG_GILES_REVERSE_CORE

  info = 0
  IF (n <= 0) RETURN
  CALL DSTEIN(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(ad(n,n), abar(n,n), wd0(n))
  wd0 = 0.0D0
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, 'L', w, wd0, z, zd, ldz, ad, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(ad, abar, wd0)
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
    DO i = 1, n-1
      ed(i) = 2.0D0 * abar(i+1, i)
    END DO
  END IF

  DEALLOCATE(ad, abar, wd0)
END SUBROUTINE DSTEIN_B

