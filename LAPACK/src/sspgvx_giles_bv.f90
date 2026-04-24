!  SSPGVX_BV: Vector reverse for SSPGVX (ITYPE=1, JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE SSPGVX_BV(itype, jobz, range, uplo, n, ap, apbar, bp, bpbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
     work, workd, lwork, iwork, liwork, ifail, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, il, iu, ldz, lwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  REAL, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  REAL, INTENT(IN) :: ap(*), bp(*)
  REAL, INTENT(OUT) :: apbar(n * (n + 1) / 2, ndir), bpbar(n * (n + 1) / 2, ndir)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: SSPGVX, SSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  REAL, ALLOCATABLE :: ap_local(:), bp_local(:), abar(:, :), bbar(:, :)
  INTEGER :: np, idir, k, info_core, i, j

  info = 0
  m = 0
  np = n * (n + 1) / 2
  IF (itype /= 1) THEN
    info = -3
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(ap_local(np), bp_local(np))
  DO k = 1, np
    ap_local(k) = ap(k)
    bp_local(k) = bp(k)
  END DO

  CALL SSPGVX(itype, jobz, range, uplo, n, ap_local, bp_local, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -4
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(abar(n, n), bbar(n, n))
  DO idir = 1, ndir
    abar = 0.0e0
    bbar = 0.0e0
    CALL SSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), ldz, abar, n, bbar, n, info_core)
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
END SUBROUTINE SSPGVX_BV
