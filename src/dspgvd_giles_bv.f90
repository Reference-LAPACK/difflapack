!  DSPGVD_BV: Vector reverse for DSPGVD (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE DSPGVD_BV(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info, &
     ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: ap(*), bp(*)
  DOUBLE PRECISION, INTENT(OUT) :: apbar(n * (n + 1) / 2, ndir), bpbar(n * (n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSPGVD, DSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: ap_local(:), bp_local(:), abar(:, :), bbar(:, :)
  INTEGER :: np, idir, k, info_core, i, j

  info = 0
  np = n * (n + 1) / 2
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

  CALL DSPGVD(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(abar(n, n), bbar(n, n))
  DO idir = 1, ndir
    abar = 0.0d0
    bbar = 0.0d0
    CALL DSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), ldz, abar, n, bbar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ap_local, bp_local, abar, bbar)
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

  DEALLOCATE(ap_local, bp_local, abar, bbar)
END SUBROUTINE DSPGVD_BV
