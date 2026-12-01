!  ZHEGVD_BV: Vector reverse for ZHEGVD (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE ZHEGVD_BV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
     work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, ldz, lwork, lrwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, n, lda), bd(ndir, ldb, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHEGVD, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME, ZLACPY

  COMPLEX*16, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, idir, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)
  COMPLEX*16, ALLOCATABLE :: ad_tmp(:, :)
  COMPLEX*16, ALLOCATABLE :: bd_tmp(:, :)

  info = 0
  IF (itype /= 1) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(alocal(n, n), blocal(n, n))

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = DCONJG(a(j, i))
          blocal(i, j) = DCONJG(b(j, i))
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
          alocal(i, j) = DCONJG(a(j, i))
          blocal(i, j) = DCONJG(b(j, i))
        END IF
      END DO
    END DO
  END IF

  CALL ZHEGVD(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, &
               rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF

  DO j = 1, n
    DO i = 1, n
      z(i, j) = alocal(i, j)
    END DO
  END DO
  DEALLOCATE(alocal, blocal)

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  ALLOCATE(ad_tmp(lda, n))
  ALLOCATE(bd_tmp(ldb, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    DO j = 1, n
      DO i = 1, n
        zd_tmp(i, j) = zd(idir, i, j)
      END DO
    END DO
    ad_tmp = (0.0D0, 0.0D0)
    bd_tmp = (0.0D0, 0.0D0)
    CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, bd_tmp, ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_tmp(i, j)
        bd(idir, i, j) = bd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp, bd_tmp)

END SUBROUTINE ZHEGVD_BV
