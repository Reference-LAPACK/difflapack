!  SSYEV_BV: Vector reverse for SSYEV (one primal, ndir SSYMM_EIG_REVERSE_CORE).
!  See DSYEV_BV.  JOBZ must be 'V'.  WORKD unused (API symmetry).
!  =====================================================================
SUBROUTINE SSYEV_BV(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, &
     lwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(OUT) :: ad(ndir, lda, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)
  LOGICAL :: LSAME
  REAL, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core
  REAL, ALLOCATABLE :: wd_tmp(:)
  REAL, ALLOCATABLE :: zd_tmp(:, :)
  REAL, ALLOCATABLE :: ad_tmp(:, :)

  EXTERNAL :: SSYEV, SSYMM_EIG_REVERSE_CORE, LSAME, SLACPY

  info = 0
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(alocal(n, n))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = a(j, i)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = a(j, i)
        END IF
      END DO
    END DO
  END IF

  CALL SSYEV(jobz, uplo, n, alocal, n, w, work, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL SLACPY('A', n, n, alocal, n, z, ldz)
  DEALLOCATE(alocal)

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  ALLOCATE(ad_tmp(lda, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    ad_tmp = 0.0E0
    CALL SSYMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp)

END SUBROUTINE SSYEV_BV
