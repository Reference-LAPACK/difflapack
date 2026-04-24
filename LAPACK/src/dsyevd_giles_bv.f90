!  DSYEVD_BV: Vector reverse for DSYEVD (one primal, ndir DSYMM_EIG_GILES_REVERSE_CORE).
!  See DSYEV_BV / DSYEVD_B.  JOBZ must be 'V'.  WORKD unused (API symmetry).
!  =====================================================================
SUBROUTINE DSYEVD_BV(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, &
     lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, liwork, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, n, lda)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  EXTERNAL :: DSYEVD, DSYMM_EIG_GILES_REVERSE_CORE, LSAME, DLACPY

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

  CALL DSYEVD(jobz, uplo, n, alocal, n, w, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL DLACPY('A', n, n, alocal, n, z, ldz)
  DEALLOCATE(alocal)

  DO idir = 1, ndir
    CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE DSYEVD_BV
