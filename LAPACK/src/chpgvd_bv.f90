!  CHPGVD_BV: Vector reverse for CHPGVD (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE CHPGVD_BV(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, lrwork, iwork, liwork, info, &
     ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, lrwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: ap(*), bp(*)
  COMPLEX, INTENT(OUT) :: apbar(ndir, n * (n + 1) / 2), bpbar(ndir, n * (n + 1) / 2)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(lrwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHPGVD, CHEMM_EIG_GEN_REVERSE_CORE, LSAME
  COMPLEX, ALLOCATABLE :: ap_local(:), bp_local(:), abar(:, :), bbar(:, :)
  INTEGER :: np, idir, k, info_core, i, j
  REAL, ALLOCATABLE :: wd_tmp(:)
  COMPLEX, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(:, :) = (0.0E0, 0.0E0)
  bpbar(:, :) = (0.0E0, 0.0E0)
  IF (itype /= 1) THEN
    info = -3
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ap_local(np), bp_local(np))
  DO k = 1, np
    ap_local(k) = ap(k)
    bp_local(k) = bp(k)
  END DO

  CALL CHPGVD(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(abar(n, n), bbar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    abar = (0.0E0, 0.0E0)
    bbar = (0.0E0, 0.0E0)
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL CHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, bbar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ap_local, bp_local, abar, bbar, wd_tmp, zd_tmp)
      RETURN
    END IF
    k = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO i = 1, j
          apbar(idir, k) = abar(i, j)
          bpbar(idir, k) = bbar(i, j)
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = j, n
          apbar(idir, k) = abar(i, j)
          bpbar(idir, k) = bbar(i, j)
          k = k + 1
        END DO
      END DO
    END IF
  END DO
  DEALLOCATE(wd_tmp, zd_tmp)

  DEALLOCATE(ap_local, bp_local, abar, bbar)
END SUBROUTINE CHPGVD_BV
