! CHPGV_BV: vector reverse-mode adjoint for CHPGV (generalized Hermitian packed).
! Supported: ITYPE=1, JOBZ='V'. RANGE is not applicable.
! One primal call, then pack (APBAR,BPBAR) for each cotangent direction.
SUBROUTINE CHPGV_BV(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info

  COMPLEX, INTENT(IN) :: ap(*), bp(*)
  COMPLEX, INTENT(OUT) :: apbar(n * (n + 1) / 2, ndir), bpbar(n * (n + 1) / 2, ndir)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, n, ldz)

  COMPLEX, INTENT(INOUT) :: work(*), workd(ndir, lwork)
  REAL, INTENT(INOUT) :: rwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: CHPGV, CHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, idir, k, info_core, i, j
  COMPLEX, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX, ALLOCATABLE :: ad_full(:, :), bd_full(:, :)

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

  CALL CHPGV(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(ad_full(n, n), bd_full(n, n))
  DO idir = 1, ndir
    ad_full = (0.0E0, 0.0E0)
    bd_full = (0.0E0, 0.0E0)
    CALL CHEMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), ldz, ad_full, n, bd_full, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ap_local, bp_local, ad_full, bd_full)
      RETURN
    END IF

    k = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO i = 1, j
          apbar(idir, k) = ad_full(i, j)
          bpbar(idir, k) = bd_full(i, j)
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = j, n
          apbar(idir, k) = ad_full(i, j)
          bpbar(idir, k) = bd_full(i, j)
          k = k + 1
        END DO
      END DO
    END IF
  END DO

  DEALLOCATE(ap_local, bp_local, ad_full, bd_full)
END SUBROUTINE CHPGV_BV

