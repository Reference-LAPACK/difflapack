!  SSYEVD_BV: Vector reverse for SSYEVD.  JOBZ must be 'V'.  WORKD unused.
!  =====================================================================
SUBROUTINE SSYEVD_BV(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, &
     lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, liwork, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(OUT) :: ad(ndir, lda, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  REAL, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  EXTERNAL :: SSYEVD, SSYMM_EIG_GILES_REVERSE_CORE, LSAME, SLACPY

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

  CALL SSYEVD(jobz, uplo, n, alocal, n, w, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL SLACPY('A', n, n, alocal, n, z, ldz)
  DEALLOCATE(alocal)

  DO idir = 1, ndir
    CALL SSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE SSYEVD_BV
