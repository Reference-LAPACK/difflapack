! SSBGVD_BV: vector reverse for SSBGVD (ITYPE=1, JOBZ=V, KA=KB).
SUBROUTINE SSBGVD_BV(itype, jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ka, kb, ldab, ldbb, ldz, lwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: ab(ldab, *), bb(ldbb, *)
  REAL, INTENT(OUT) :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: SSBGVD, SSYMM_EIG_GEN_REVERSE_CORE, LSAME
  REAL, ALLOCATABLE :: ab_local(:, :), bb_local(:, :), ad_full(:, :), bd_full(:, :)
  INTEGER :: kd, idir, i, j, info_core
  REAL, ALLOCATABLE :: wd_tmp(:)
  REAL, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  abd(:, :, :) = 0.0e0
  bbd(:, :, :) = 0.0e0
  IF (itype /= 1) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -2
    RETURN
  END IF
  IF (ka /= kb) THEN
    info = -5
    RETURN
  END IF
  kd = ka

  ALLOCATE(ab_local(ldab, n), bb_local(ldbb, n))
  ab_local(1:ldab, 1:n) = ab(1:ldab, 1:n)
  bb_local(1:ldbb, 1:n) = bb(1:ldbb, 1:n)
  CALL SSBGVD(jobz, uplo, n, ka, kb, ab_local, ldab, bb_local, ldbb, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ab_local, bb_local)
    RETURN
  END IF

  ALLOCATE(ad_full(n, n), bd_full(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    ad_full = 0.0e0
    bd_full = 0.0e0
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL SSYMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, ad_full, n, bd_full, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ad_full, bd_full, ab_local, bb_local, wd_tmp, zd_tmp)
      RETURN
    END IF
    IF (LSAME(uplo, 'L')) THEN
      DO j = 1, n
        DO i = j, MIN(n, j + kd)
          abd(idir, 1 + i - j, j) = ad_full(i, j)
          bbd(idir, 1 + i - j, j) = bd_full(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = MAX(1, j - kd), j
          abd(idir, kd + 1 + i - j, j) = ad_full(i, j)
          bbd(idir, kd + 1 + i - j, j) = bd_full(i, j)
        END DO
      END DO
    END IF
  END DO
  DEALLOCATE(wd_tmp, zd_tmp)
  DEALLOCATE(ad_full, bd_full, ab_local, bb_local)
END SUBROUTINE SSBGVD_BV
