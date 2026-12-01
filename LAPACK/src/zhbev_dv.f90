!  ZHBEV_DV: vector forward mode — restore AB before each ZHBEV_D (primal destroys AB).
!
!  =====================================================================
SUBROUTINE ZHBEV_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  COMPLEX*16, INTENT(INOUT) :: ab(ldab, n)
  COMPLEX*16, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(*)

  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0), CZERO = (0.0d0, 0.0d0)

  INTEGER :: idir, i, j

  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: ab_save
  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: abd_tmp, zd_tmp
  DOUBLE PRECISION :: wd_tmp(n)

  EXTERNAL :: ZHBEV_D, ZLACPY

  IF (lwork == -1) THEN
    work(1) = DBLE(max(1, 3*n - 2))
    info = 0
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  ALLOCATE(abd_tmp(ldab, n), zd_tmp(n, ldz))
  CALL ZLACPY('A', ldab, n, ab, ldab, ab_save, ldab)
  DO idir = 1, ndir
    CALL ZLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
    END DO
    CALL ZHBEV_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
         w, wd_tmp, z, zd_tmp, ldz, work, workd(1, idir), rwork, rworkd, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_save, abd_tmp, zd_tmp)

END SUBROUTINE ZHBEV_DV
