! ZHBGVD_BV: vector reverse for ZHBGV (JOBZ=V, KA=KB).
SUBROUTINE ZHBGVD_BV(jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, w, wd, z, zd, ldz, &
     work, workd, lwork, rwork, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ka, kb, ldab, ldbb, ldz, lwork, lrwork, liwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: ab(ldab, *), bb(ldbb, *)
  COMPLEX*16, INTENT(OUT) :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHBGVD, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: ab_local(:, :), bb_local(:, :), ad_full(:, :), bd_full(:, :)
  INTEGER :: kd, idir, i, j, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  abd(:, :, :) = (0.0D0, 0.0D0)
  bbd(:, :, :) = (0.0D0, 0.0D0)
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. (LSAME(uplo, 'L') .OR. LSAME(uplo, 'U'))) THEN
    info = -2
    RETURN
  END IF
  IF (ka /= kb) THEN
    info = -3
    RETURN
  END IF
  kd = ka

  ALLOCATE(ab_local(ldab, n), bb_local(ldbb, n))
  ab_local(1:ldab, 1:n) = ab(1:ldab, 1:n)
  bb_local(1:ldbb, 1:n) = bb(1:ldbb, 1:n)
  CALL ZHBGVD(jobz, uplo, n, ka, kb, ab_local, ldab, bb_local, ldbb, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ab_local, bb_local)
    RETURN
  END IF

  ALLOCATE(ad_full(n, n), bd_full(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    ad_full = (0.0D0, 0.0D0)
    bd_full = (0.0D0, 0.0D0)
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, ad_full, n, bd_full, n, info_core)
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
END SUBROUTINE ZHBGVD_BV
