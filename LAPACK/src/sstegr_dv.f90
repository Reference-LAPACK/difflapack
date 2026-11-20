!  SSTEGR_DV: vector-direction forward mode for SSTEGR.
!  Restores (d,e) before each SSTEGR_D.
!  JOBZ='V': Z restored from entry snapshot each direction (see DSTEGR_DV header).
!
!  =====================================================================
SUBROUTINE SSTEGR_DV(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, &
     m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: il, iu, ldz, liwork, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

  INTEGER :: isuppz(2*n), iwork(*)
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(IN) :: dd(ndir, n), ed(ndir, n-1)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  REAL, INTENT(INOUT) :: z(ldz, n)
  REAL, INTENT(OUT) :: zd(ndir, n, ldz)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir, i, j
  REAL :: d0(n), e0(max(1, n - 1))
  REAL :: dd_tmp(n), ed_tmp(max(1, n - 1)), wd_tmp(n)
  REAL, DIMENSION(:, :), ALLOCATABLE :: z_save, zd_tmp
  LOGICAL, EXTERNAL :: LSAME

  EXTERNAL :: SSTEGR_D, SLACPY

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  d0(1:n) = d(1:n)
  IF (n > 1) e0(1:n-1) = e(1:n-1)

  IF (LSAME(jobz, 'V')) THEN
    ALLOCATE(z_save(ldz, n))
    CALL SLACPY('A', ldz, n, z, ldz, z_save, ldz)
  END IF
  ALLOCATE(zd_tmp(n, ldz))

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
    IF (LSAME(jobz, 'V')) THEN
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    dd_tmp(1:n) = dd(1, 1:n)
    IF (n > 1) ed_tmp(1:n-1) = ed(1, 1:n-1)
    CALL SSTEGR_D(jobz, range, n, d, dd_tmp, e, ed_tmp, vl, vu, il, iu, abstol, &
         m, w, wd_tmp, z, zd_tmp, ldz, isuppz, work, workd(1, 1), lwork, &
         iwork, liwork, info)
    wd(1, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(1, i, j) = zd_tmp(i, j)
      END DO
    END DO
    IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
    DEALLOCATE(zd_tmp)
    RETURN
  END IF

  DO idir = 1, ndir
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
    dd_tmp(1:n) = dd(idir, 1:n)
    IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
    IF (LSAME(jobz, 'V')) THEN
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL SSTEGR_D(jobz, range, n, d, dd_tmp, e, ed_tmp, vl, vu, il, iu, abstol, &
         m, w, wd_tmp, z, zd_tmp, ldz, isuppz, work, workd(1, idir), lwork, &
         iwork, liwork, info)
    IF (info /= 0 .OR. m == 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      DEALLOCATE(zd_tmp)
      RETURN
    END IF
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
  DEALLOCATE(zd_tmp)

END SUBROUTINE SSTEGR_DV
