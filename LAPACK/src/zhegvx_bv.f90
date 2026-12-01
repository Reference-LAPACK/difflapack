!  ZHEGVX_BV: Vector reverse for ZHEGVX (ITYPE=1, JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE ZHEGVX_BV(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, abstol, &
     m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, ifail, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, ldz, lwork, lrwork, liwork, il, iu, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, n, lda), bd(ndir, ldb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(lrwork), rworkd(ndir, lrwork)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHEGVX, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: alocal(:, :), blocal(:, :), zlocal(:, :)
  INTEGER :: info_core, i, j, idir
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)
  COMPLEX*16, ALLOCATABLE :: ad_tmp(:, :)
  COMPLEX*16, ALLOCATABLE :: bd_tmp(:, :)

  info = 0
  m = 0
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

  ALLOCATE(alocal(n, n), blocal(n, n), zlocal(n, n))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = CONJG(a(j, i))
          blocal(i, j) = CONJG(b(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = CONJG(a(j, i))
          blocal(i, j) = CONJG(b(j, i))
        END IF
      END DO
    END DO
  END IF

  CALL ZHEGVX(itype, jobz, range, uplo, n, alocal, n, blocal, n, vl, vu, il, iu, abstol, &
              m, w, zlocal, n, work, lwork, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal, zlocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -4
    DEALLOCATE(alocal, blocal, zlocal)
    RETURN
  END IF

  z(1:n, 1:n) = zlocal(1:n, 1:n)
  DEALLOCATE(alocal, blocal, zlocal)

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  ALLOCATE(ad_tmp(lda, n))
  ALLOCATE(bd_tmp(ldb, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    ad_tmp = (0.0d0, 0.0d0)
    bd_tmp = (0.0d0, 0.0d0)
    CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, bd_tmp, ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
    bd(idir, 1:ldb, 1:n) = bd_tmp(1:ldb, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp, bd_tmp)

END SUBROUTINE ZHEGVX_BV
