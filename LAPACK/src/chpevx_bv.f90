!  CHPEVX_BV: Vector reverse for CHPEVX (JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE CHPEVX_BV(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, &
     rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, il, iu, ldz, lwork, ndir
  REAL, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX, INTENT(IN) :: ap(*)
  COMPLEX, INTENT(OUT) :: apbar(ndir, n * (n + 1) / 2)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHPEVX, CHEMM_EIG_REVERSE_CORE, LSAME
  COMPLEX, ALLOCATABLE :: aplocal(:), abar(:, :)
  INTEGER :: idir, k, np, info_core, j, i
  REAL, ALLOCATABLE :: wd_tmp(:)
  COMPLEX, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  m = 0
  np = n * (n + 1) / 2
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(aplocal(np))
  aplocal(1:np) = ap(1:np)

  CALL CHPEVX(jobz, range, uplo, n, aplocal, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(aplocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -3
    DEALLOCATE(aplocal)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL CHEMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(abar, aplocal, wd_tmp, zd_tmp)
      RETURN
    END IF
    k = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO i = 1, j
          apbar(idir, k) = abar(i, j)
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = j, n
          apbar(idir, k) = abar(i, j)
          k = k + 1
        END DO
      END DO
    END IF
  END DO
  DEALLOCATE(wd_tmp, zd_tmp)

  DEALLOCATE(abar, aplocal)
END SUBROUTINE CHPEVX_BV
