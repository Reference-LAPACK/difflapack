! CHBGVX_BV: vector reverse for CHBGVX (ITYPE=1, JOBZ=V, RANGE=A, M=N, KA=KB).
SUBROUTINE CHBGVX_BV(itype, jobz, range, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, iwork, ifail, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ka, kb, ldab, ldbb, ldq, il, iu, ldz, lwork, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  REAL, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX, INTENT(IN) :: ab(ldab, *), bb(ldbb, *), q(ldq, *)
  COMPLEX, INTENT(OUT) :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHBGVX, CHEMM_EIG_GEN_REVERSE_CORE, LSAME
  COMPLEX, ALLOCATABLE :: ab_local(:, :), bb_local(:, :), q_local(:, :), ad_full(:, :), bd_full(:, :)
  INTEGER :: kd, idir, i, j, info_core
  REAL, ALLOCATABLE :: wd_tmp(:)
  COMPLEX, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  m = 0
  abd(:, :, :) = (0.0E0, 0.0E0)
  bbd(:, :, :) = (0.0E0, 0.0E0)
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
  IF (ka /= kb) THEN
    info = -6
    RETURN
  END IF
  kd = ka

  ALLOCATE(ab_local(ldab, n), bb_local(ldbb, n), q_local(ldq, n))
  ab_local(1:ldab, 1:n) = ab(1:ldab, 1:n)
  bb_local(1:ldbb, 1:n) = bb(1:ldbb, 1:n)
  q_local(1:ldq, 1:n) = q(1:ldq, 1:n)
  CALL CHBGVX(jobz, range, uplo, n, ka, kb, ab_local, ldab, bb_local, ldbb, q_local, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(ab_local, bb_local, q_local)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -20
    DEALLOCATE(ab_local, bb_local, q_local)
    RETURN
  END IF

  ALLOCATE(ad_full(n, n), bd_full(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    ad_full = (0.0E0, 0.0E0)
    bd_full = (0.0E0, 0.0E0)
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL CHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, ad_full, n, bd_full, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(ad_full, bd_full, ab_local, bb_local, q_local, wd_tmp, zd_tmp)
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
  DEALLOCATE(ad_full, bd_full, ab_local, bb_local, q_local)
END SUBROUTINE CHBGVX_BV
