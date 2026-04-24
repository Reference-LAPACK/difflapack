!  DSTEGR_DV: vector-direction forward mode for DSTEGR.
!  Restores (d,e) before each DSTEGR_D.
!  JOBZ='V': Z restored from entry snapshot each direction (caller may supply a
!            nontrivial orthogonal factor on entry; standard tridiagonal use is Z=I or undefined).
!
!  =====================================================================
SUBROUTINE DSTEGR_DV(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, &
     m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: il, iu, ldz, liwork, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

  INTEGER :: isuppz(2*n), iwork(*)
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: dd(ndir, n), ed(ndir, n-1)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n)
  DOUBLE PRECISION, INTENT(INOUT) :: z(ldz, n)
  DOUBLE PRECISION, INTENT(OUT) :: zd(ndir, ldz, n)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir, i, j
  DOUBLE PRECISION :: d0(n), e0(max(1, n - 1))
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: z_save, zd_tmp
  DOUBLE PRECISION :: dd_tmp(n), ed_tmp(max(1, n - 1))
  DOUBLE PRECISION :: wd_tmp(n)
  LOGICAL, EXTERNAL :: LSAME

  EXTERNAL :: DSTEGR_D, DLACPY

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  d0(1:n) = d(1:n)
  IF (n > 1) e0(1:n-1) = e(1:n-1)

  IF (LSAME(jobz, 'V')) THEN
    ALLOCATE(z_save(ldz, n))
    CALL DLACPY('A', ldz, n, z, ldz, z_save, ldz)
  END IF
  ALLOCATE(zd_tmp(ldz, n))

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
    IF (LSAME(jobz, 'V')) THEN
      CALL DLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL DSTEGR_D(jobz, range, n, d, dd(1, 1), e, ed(1, 1), vl, vu, il, iu, abstol, &
         m, w, wd_tmp, z, zd_tmp, ldz, isuppz, work, workd(1, 1), lwork, &
         iwork, liwork, info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldz
        zd(1, i, j) = zd_tmp(i, j)
      END DO
    END DO
    IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
    IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)
    RETURN
  END IF

  DO idir = 1, ndir
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
    dd_tmp(1:n) = dd(idir, 1:n)
    IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
    IF (LSAME(jobz, 'V')) THEN
      CALL DLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL DSTEGR_D(jobz, range, n, d, dd_tmp, e, ed_tmp, vl, vu, il, iu, abstol, &
         m, w, wd_tmp, z, zd_tmp, ldz, isuppz, work, workd(idir, 1), lwork, &
         iwork, liwork, info)
    IF (info /= 0 .OR. m == 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)
      RETURN
    END IF
    DO j = 1, n
      DO i = 1, ldz
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
    wd(idir, 1:n) = wd_tmp(1:n)
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
  IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)

END SUBROUTINE DSTEGR_DV
