!  DSYEVR_BV: Vector reverse mode for DSYEVR (multiple cotangent directions).
!
!  One primal DSYEVR on a full dense copy of A; eigenpairs (W,Z) and M are shared
!  by all directions.  For each idir = 1..NDIR, cotangents wd(idir, :) and
!  zd(idir, :, :) are mapped to ad(idir, :, :) via DSYMM_EIG_REVERSE_CORE
!  (same rule as DSYEVR_B).
!
!  JOBZ must be 'V'.  Full spectrum only (M = N); otherwise INFO = -2 and AD is
!  zeroed.  WORKD is reserved for API symmetry; unused internally.
!
!  =====================================================================
SUBROUTINE DSYEVR_BV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, &
     w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, il, iu, ldz, liwork, lwork, ndir
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, ldz, n)
  INTEGER, INTENT(OUT) :: isuppz(*)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: ad_tmp(:, :)
  EXTERNAL :: DSYEVR, DSYMM_EIG_REVERSE_CORE, LSAME

  info = 0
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

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = 0.0d0
        END DO
      END DO
    END DO
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL DSYEVR(jobz, range, uplo, n, alocal, n, vl, vu, il, iu, abstol, m, w, z, ldz, &
       isuppz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = 0.0d0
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
          ad(idir, i, j) = 0.0d0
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
    ad_tmp = 0.0D0
    ! Core expects contiguous (wd, zd, ad) for a single direction; copy to temporaries.
    CALL DSYMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp)

END SUBROUTINE DSYEVR_BV
