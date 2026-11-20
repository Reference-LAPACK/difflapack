!  DSYEV_BV: Vector reverse mode for DSYEV (multiple cotangent directions).
!
!  One primal DSYEV on a full dense copy of A; eigenpairs (W,Z) are shared by
!  all directions.  For each idir = 1..NDIR, cotangents wd(idir, :) and zd(idir, :, :)
!  are mapped to ad(idir, :, :) via DSYMM_EIG_REVERSE_CORE (same rule as DSYEV_B).
!
!  JOBZ must be 'V'.  WORKD is reserved for API symmetry with DSYEV_DV; not used here.
!
!  =====================================================================
SUBROUTINE DSYEV_BV(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, &
     lwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, ldz, n)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  LOGICAL :: LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core
  DOUBLE PRECISION, ALLOCATABLE :: wd_tmp(:)
  DOUBLE PRECISION, ALLOCATABLE :: zd_tmp(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: ad_tmp(:, :)

  EXTERNAL :: DSYEV, DSYMM_EIG_REVERSE_CORE, LSAME, DLACPY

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

  CALL DSYEV(jobz, uplo, n, alocal, n, w, work, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL DLACPY('A', n, n, alocal, n, z, ldz)
  DEALLOCATE(alocal)

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  ALLOCATE(ad_tmp(lda, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    ad_tmp = 0.0D0
    CALL DSYMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp)

END SUBROUTINE DSYEV_BV
