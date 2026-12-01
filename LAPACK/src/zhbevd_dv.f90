!  ZHBEVD_DV: vector forward mode — restore AB before each ZHBEVD_D (primal destroys AB).
!
!  =====================================================================
SUBROUTINE ZHBEVD_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, lrwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  COMPLEX*16, INTENT(INOUT) :: ab(ldab, n)
  COMPLEX*16, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX*16, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX*16 :: work(*), workd(MAX(1, LWORK), ndir)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0), CZERO = (0.0d0, 0.0d0)

  INTEGER :: idir, i, j

  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: ab_save
  COMPLEX*16, DIMENSION(:, :), ALLOCATABLE :: abd_tmp, zd_tmp
  DOUBLE PRECISION :: wd_tmp(n)

  EXTERNAL :: ZHBEVD_D, ZLACPY

  ALLOCATE(ab_save(ldab, n))
  ALLOCATE(abd_tmp(ldab, n), zd_tmp(n, ldz))
  CALL ZLACPY('A', ldab, n, ab, ldab, ab_save, ldab)

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    CALL ZLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(1, i, j)
      END DO
    END DO
    CALL ZHBEVD_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
                  w, wd_tmp, z, zd_tmp, ldz, &
                  work, workd(1, 1), lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    DEALLOCATE(ab_save, abd_tmp, zd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL ZLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
    END DO
    CALL ZHBEVD_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
         w, wd_tmp, z, zd_tmp, ldz, &
         work, workd(1, idir), lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_save, abd_tmp, zd_tmp)

END SUBROUTINE ZHBEVD_DV
