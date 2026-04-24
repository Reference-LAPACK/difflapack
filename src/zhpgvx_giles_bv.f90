! ZHPGVX_BV: vector reverse-mode adjoint for ZHPGVX (generalized Hermitian packed expert driver).
! Supported: ITYPE=1, JOBZ='V', RANGE='A' only (full spectrum, m = n).
SUBROUTINE ZHPGVX_BV(itype, jobz, range, uplo, n, ap, apbar, bp, bpbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, n, il, iu, ldz, lwork, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info

  COMPLEX*16, INTENT(IN) :: ap(*), bp(*)
  COMPLEX*16, INTENT(OUT) :: apbar(n * (n + 1) / 2, ndir), bpbar(n * (n + 1) / 2, ndir)

  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)

  COMPLEX*16, INTENT(INOUT) :: work(*), workd(ndir, lwork)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHPGVX, ZHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, idir, k, info_core, i, j
  COMPLEX*16, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX*16, ALLOCATABLE :: ad_full(:, :), bd_full(:, :)

  info = 0
  m = 0
  np = n * (n + 1) / 2
  apbar(:, :) = (0.0D0, 0.0D0)
  bpbar(:, :) = (0.0D0, 0.0D0)

  IF (itype /= 1) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -2
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -3
    RETURN
  END IF

  ALLOCATE(ap_local(np), bp_local(np))
  DO k = 1, np
    ap_local(k) = ap(k)
    bp_local(k) = bp(k)
  END DO

  CALL ZHPGVX(itype, jobz, range, uplo, n, ap_local, bp_local, vl, vu, il, iu, abstol, m, w, z, ldz, &
              work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -4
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
END SUBROUTINE ZHPGVX_BV

