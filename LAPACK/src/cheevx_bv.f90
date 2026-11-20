!  CHEEVX_BV: Vector reverse for CHEEVX.  Full spectrum M = N only; else INFO = -2.
!  =====================================================================
SUBROUTINE CHEEVX_BV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, &
     wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, il, iu, ndir
  INTEGER, INTENT(OUT) :: m, info
  REAL, INTENT(IN) :: abstol, vl, vu
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, lda, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(7 * n), rworkd(ndir, 7 * n)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  COMPLEX, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  REAL, ALLOCATABLE :: wd_tmp(:)
  COMPLEX, ALLOCATABLE :: zd_tmp(:, :)
  COMPLEX, ALLOCATABLE :: ad_tmp(:, :)
  EXTERNAL :: CHEEVX, CHEMM_EIG_REVERSE_CORE, LSAME

  info = 0
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    RETURN
  END IF

  ALLOCATE(alocal(n, n))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = CONJG(a(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = CONJG(a(j, i))
        END IF
      END DO
    END DO
  END IF

  CALL CHEEVX(jobz, range, uplo, n, alocal, n, vl, vu, il, iu, abstol, m, w, z, ldz, &
       work, lwork, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = (0.0e0, 0.0e0)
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
          ad(idir, i, j) = (0.0e0, 0.0e0)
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
    ad_tmp = (0.0E0, 0.0E0)
    CALL CHEMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp)

END SUBROUTINE CHEEVX_BV
