!  SSPEVD_BV: Vector reverse for SSPEVD.
!  =====================================================================
SUBROUTINE SSPEVD_BV(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz, lwork, liwork, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: ap(*)
  REAL, INTENT(OUT) :: apbar(ndir, n * (n + 1) / 2)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)
  INTEGER :: iwork(liwork)
  LOGICAL :: LSAME
  EXTERNAL :: SSPEVD, SSYMM_EIG_REVERSE_CORE, LSAME
  REAL, ALLOCATABLE :: aplocal(:), abar(:, :)
  INTEGER :: idir, k, np, info_core, j, i
  REAL, ALLOCATABLE :: wd_tmp(:)
  REAL, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  np = n * (n + 1) / 2
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(aplocal(np))
  aplocal(1:np) = ap(1:np)

  CALL SSPEVD(jobz, uplo, n, aplocal, w, z, ldz, work, lwork, iwork, liwork, info)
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
    CALL SSYMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, info_core)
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
END SUBROUTINE SSPEVD_BV
