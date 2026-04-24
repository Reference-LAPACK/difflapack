! ZHPGV_BV: vector reverse-mode adjoint for ZHPGV (generalized Hermitian packed, double precision).
! Supported: ITYPE=1, JOBZ='V'.
SUBROUTINE ZHPGV_BV(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info

  COMPLEX*16, INTENT(IN) :: ap(*), bp(*)
  COMPLEX*16, INTENT(OUT) :: apbar(n * (n + 1) / 2, ndir), bpbar(n * (n + 1) / 2, ndir)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)

  COMPLEX*16, INTENT(INOUT) :: work(*), workd(ndir, lwork)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHPGV, ZHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, idir, k, info_core, i, j
  COMPLEX*16, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX*16, ALLOCATABLE :: ad_full(:, :), bd_full(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(:, :) = (0.0D0, 0.0D0)
  bpbar(:, :) = (0.0D0, 0.0D0)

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

  CALL ZHPGV(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(ad_full(n, n), bd_full(n, n))
  DO idir = 1, ndir
    ad_full = (0.0D0, 0.0D0)
    bd_full = (0.0D0, 0.0D0)
    CALL ZHEMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), ldz, ad_full, n, bd_full, n, info_core)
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
END SUBROUTINE ZHPGV_BV

