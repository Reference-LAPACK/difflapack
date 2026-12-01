!  CHBEVD_BV: Vector reverse for DSBEV (JOBZ=V, full spectrum).
!  =====================================================================
SUBROUTINE CHBEVD_BV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldz, lwork, lrwork, liwork, ndir
  INTEGER :: iwork(liwork)
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: ab(ldab, *)
  COMPLEX, INTENT(OUT) :: abd(ndir, ldab, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, ldz, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(*), rworkd(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHBEVD, CHEMM_EIG_REVERSE_CORE, LSAME
  COMPLEX, ALLOCATABLE :: ablocal(:, :), abar(:, :)
  INTEGER :: idir, j, i, info_core
  REAL, ALLOCATABLE :: wd_tmp(:)
  COMPLEX, ALLOCATABLE :: zd_tmp(:, :)

  info = 0
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ablocal(ldab, n))
  ablocal(1:ldab, 1:n) = ab(1:ldab, 1:n)

  CALL CHBEVD(jobz, uplo, n, kd, ablocal, ldab, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ablocal)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    CALL CHEMM_EIG_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, ldz, abar, n, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      DEALLOCATE(abar, ablocal, wd_tmp, zd_tmp)
      RETURN
    END IF

    abd(idir, 1:ldab, 1:n) = (0.0E0, 0.0E0)
    IF (LSAME(uplo, 'L')) THEN
      DO j = 1, n
        DO i = j, MIN(n, j + kd)
          abd(idir, 1 + i - j, j) = abar(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = MAX(1, j - kd), j
          abd(idir, kd + 1 + i - j, j) = abar(i, j)
        END DO
      END DO
    END IF
  END DO
  DEALLOCATE(wd_tmp, zd_tmp)

  DEALLOCATE(abar, ablocal)
END SUBROUTINE CHBEVD_BV
