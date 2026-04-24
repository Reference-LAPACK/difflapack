! CHPGV_B: reverse-mode adjoint for CHPGV (generalized Hermitian packed).
! Supported: ITYPE=1, JOBZ='V'. Uses CHPGV for primal and CHEMM_EIG_GEN_GILES_REVERSE_CORE for packed adjoints.
SUBROUTINE CHPGV_B(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, rwork, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, n, ldz
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info

  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  COMPLEX, INTENT(OUT) :: apbar(*), bpbar(*)
  REAL, INTENT(OUT) :: w(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(INOUT) :: ap(*), bp(*)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: CHPGV, CHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, k, info_core, i, j
  COMPLEX, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX, ALLOCATABLE :: ad_full(:, :), bd_full(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = (0.0E0, 0.0E0)
  bpbar(1:np) = (0.0E0, 0.0E0)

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
  ad_full = (0.0E0, 0.0E0)
  bd_full = (0.0E0, 0.0E0)
  CALL CHEMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad_full, n, bd_full, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(ap_local, bp_local, ad_full, bd_full)
    RETURN
  END IF

  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO i = 1, j
        apbar(k) = ad_full(i, j)
        bpbar(k) = bd_full(i, j)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = j, n
        apbar(k) = ad_full(i, j)
        bpbar(k) = bd_full(i, j)
        k = k + 1
      END DO
    END DO
  END IF

  DEALLOCATE(ap_local, bp_local, ad_full, bd_full)
END SUBROUTINE CHPGV_B
