SUBROUTINE DSTEGR_B(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: n, il, iu, ldz, lwork, liwork
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: dd(*), ed(*), w(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz, *)
  INTEGER, INTENT(INOUT) :: isuppz(*), iwork(*)
  DOUBLE PRECISION, ALLOCATABLE :: ad(:, :), abar(:, :)
  INTEGER :: i, j, info_core
  LOGICAL :: LSAME
  EXTERNAL :: DSTEGR, DSYMM_EIG_GILES_REVERSE_CORE, LSAME

  info = 0
  m = 0
  IF (n <= 0) RETURN
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  CALL DSTEGR(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(ad(n, n), abar(n, n))
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, 'L', w, wd, z, zd, ldz, ad, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(ad, abar)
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

  DEALLOCATE(ad, abar)
END SUBROUTINE DSTEGR_B

