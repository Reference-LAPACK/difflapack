!  CHBEV_DV: vector forward mode — restore AB before each CHBEV_D (primal destroys AB).
!
!  =====================================================================
SUBROUTINE CHBEV_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  COMPLEX, INTENT(INOUT) :: ab(ldab, n)
  COMPLEX, INTENT(IN) :: abd(ndir, ldab, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*), rworkd(*)

  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0), CZERO = (0.0E0, 0.0E0)

  INTEGER :: idir, i, j

  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: ab_save
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: abd_tmp, zd_tmp
  REAL :: wd_tmp(n)

  EXTERNAL :: CHBEV_D, CLACPY

  IF (lwork == -1) THEN
    work(1) = REAL(max(1, 3*n - 2))
    info = 0
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  ALLOCATE(abd_tmp(ldab, n), zd_tmp(n, ldz))
  CALL CLACPY('A', ldab, n, ab, ldab, ab_save, ldab)
  DO idir = 1, ndir
    CALL CLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
    END DO
    CALL CHBEV_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
         w, wd_tmp, z, zd_tmp, ldz, work, workd(1, idir), rwork, rworkd, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_save, abd_tmp, zd_tmp)

END SUBROUTINE CHBEV_DV
