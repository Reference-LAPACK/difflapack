!  ZHPGVD_BV: Vector reverse for ZHPGVD (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE ZHPGVD_BV(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, lrwork, iwork, liwork, info, &
     ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, lrwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: ap(*), bp(*)
  COMPLEX*16, INTENT(OUT) :: apbar(ndir, n * (n + 1) / 2), bpbar(ndir, n * (n + 1) / 2)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(lrwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHPGVD, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: ap_local(:), bp_local(:), abar(:, :), bbar(:, :)
  INTEGER :: np, idir, k, info_core, i, j
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(:, :) = (0.0d0, 0.0d0)
  bpbar(:, :) = (0.0d0, 0.0d0)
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

  CALL ZHPGVD(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(abar(n, n), bbar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    abar = (0.0d0, 0.0d0)
    bbar = (0.0d0, 0.0d0)
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, bbar, n, info_core)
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
END SUBROUTINE ZHPGVD_BV
