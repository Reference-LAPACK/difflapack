!  ZHEEVR_BV: Vector reverse for ZHEEVR.  Full spectrum M = N only; else INFO = -2.
!  =====================================================================
SUBROUTINE ZHEEVR_BV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, &
     w, wd, z, zd, ldz, isuppz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, &
     info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, lrwork, liwork, il, iu, ndir
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  COMPLEX*16, INTENT(IN) :: zd(ndir, ldz, n)
  INTEGER, INTENT(OUT) :: isuppz(*)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(lrwork), rworkd(ndir, lrwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  COMPLEX*16, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  COMPLEX*16, ALLOCATABLE :: zd_tmp(:, :)
  COMPLEX*16, ALLOCATABLE :: ad_tmp(:, :)
  EXTERNAL :: ZHEEVR, ZHEMM_EIG_REVERSE_CORE, LSAME

  info = 0
  ALLOCATE(alocal(n, n))

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = DCONJG(a(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = DCONJG(a(j, i))
        END IF
      END DO
    END DO
  END IF

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = (0.0d0, 0.0d0)
        END DO
      END DO
    END DO
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL ZHEEVR(jobz, range, uplo, n, alocal, n, vl, vu, il, iu, abstol, m, w, z, ldz, &
       isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = (0.0d0, 0.0d0)
        END DO
      END DO
    END DO
    DEALLOCATE(alocal)
    RETURN
  END IF

  IF (m /= n) THEN
    info = -2
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = (0.0d0, 0.0d0)
        END DO
      END DO
    END DO
    DEALLOCATE(alocal)
    RETURN
  END IF

  DEALLOCATE(alocal)

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  ALLOCATE(ad_tmp(lda, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    ad_tmp = (0.0D0, 0.0D0)
    CALL ZHEMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp)

END SUBROUTINE ZHEEVR_BV
