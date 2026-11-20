!  DSBEVD_DV: vector forward mode — restore AB before each DSBEVD_D (primal destroys AB).
!
!  =====================================================================
SUBROUTINE DSBEVD_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, n)
  DOUBLE PRECISION, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir, i, j

  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ab_save
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: abd_tmp, zd_tmp
  DOUBLE PRECISION :: wd_tmp(n)

  EXTERNAL :: DSBEVD_D, DLACPY

  ALLOCATE(ab_save(ldab, n))
  ALLOCATE(abd_tmp(ldab, n), zd_tmp(n, ldz))
  CALL DLACPY('A', ldab, n, ab, ldab, ab_save, ldab)

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    CALL DLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(1, i, j)
      END DO
    END DO
    CALL DSBEVD_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
                  w, wd_tmp, z, zd_tmp, ldz, &
                  work, workd(1, 1), lwork, iwork, liwork, info)
    DEALLOCATE(ab_save, abd_tmp, zd_tmp)
    RETURN
  END IF
  DO idir = 1, ndir
    CALL DLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
    END DO
    CALL DSBEVD_D(jobz, uplo, n, kd, ab, abd_tmp, ldab, &
                  w, wd_tmp, z, zd_tmp, ldz, &
                  work, workd(1, idir), lwork, iwork, liwork, info)
    IF (INFO /= 0) THEN
      DEALLOCATE(ab_save, abd_tmp, zd_tmp)
      RETURN
    END IF
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_save, abd_tmp, zd_tmp)

END SUBROUTINE DSBEVD_DV
