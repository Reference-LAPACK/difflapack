!  ZHPEV_BV: Vector reverse for ZHPEV (JOBZ=V, full spectrum).
!  =====================================================================
SUBROUTINE ZHPEV_BV(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: ap(*)
  COMPLEX*16, INTENT(OUT) :: apbar(ndir, n * (n + 1) / 2)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(max(1, 3 * n - 2)), rworkd(max(1, 3 * n - 2), ndir)
  LOGICAL :: LSAME
  EXTERNAL :: ZHPEV, ZHEMM_EIG_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: aplocal(:), abar(:, :)
  INTEGER :: idir, k, np, info_core, j, i
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  np = n * (n + 1) / 2
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(aplocal(np))
  aplocal(1:np) = ap(1:np)

  CALL ZHPEV(jobz, uplo, n, aplocal, w, z, ldz, work, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(aplocal)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL ZHEMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, info_core)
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
END SUBROUTINE ZHPEV_BV
