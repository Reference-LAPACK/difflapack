SUBROUTINE DSTEVX_B(jobz, range, n, dd, ed, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: n, il, iu, ldz
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(OUT) :: dd(n), ed(*), w(*), z(ldz,*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz,*)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSTEVX, DSYMM_EIG_GILES_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: ad(:,:), abar(:,:)
  INTEGER :: i, j, info_core

  info = 0; m = 0
  IF (n < 1) RETURN
  IF (.NOT. LSAME(jobz,'V')) THEN; info = -1; RETURN; END IF
  IF (.NOT. LSAME(range,'A')) THEN; info = -2; RETURN; END IF

  CALL DSTEVX(jobz, range, n, dd, ed, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN; info = -3; RETURN; END IF

  ALLOCATE(ad(n,n))
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, 'L', w, wd, z, zd, ldz, ad, n, info_core)
  IF (info_core /= 0) THEN; info = info_core; DEALLOCATE(ad); RETURN; END IF

  ALLOCATE(abar(n,n)); abar = 0.0d0
  DO j = 1, n
    DO i = j, n
      IF (i == j) THEN
        abar(i,j) = ad(i,j)
      ELSE
        abar(i,j) = 0.5d0 * ad(i,j)
      END IF
      abar(j,i) = abar(i,j)
    END DO
  END DO
  DO i = 1, n
    dd(i) = abar(i,i)
  END DO
  IF (n > 1) THEN
    DO i = 1, n-1
      ed(i) = 2.0d0 * abar(i+1,i)
    END DO
  END IF
  DEALLOCATE(ad,abar)
END SUBROUTINE DSTEVX_B

