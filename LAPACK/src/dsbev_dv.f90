!  DSBEV_DV: vector forward mode — restore AB before each DSBEV_D (primal destroys AB).
!
!  =====================================================================
SUBROUTINE DSBEV_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, n)
  DOUBLE PRECISION, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir, i, j

  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ab_save
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: abd_tmp, zd_tmp
  DOUBLE PRECISION :: wd_tmp(n)

  EXTERNAL :: DSBEV_D, DLACPY

  IF (lwork == -1) THEN
    work(1) = DBLE(max(1, 3*n - 2))
    info = 0
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  ALLOCATE(abd_tmp(ldab, n), zd_tmp(n, ldz))
  CALL DLACPY('A', ldab, n, ab, ldab, ab_save, ldab)
  DO idir = 1, ndir
    CALL DLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
    END DO
    CALL DSBEV_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
         w, wd_tmp, z, zd_tmp, ldz, work, workd(1, idir), info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_save, abd_tmp, zd_tmp)

END SUBROUTINE DSBEV_DV
