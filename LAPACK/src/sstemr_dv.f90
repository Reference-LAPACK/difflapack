!  SSTEMR_DV: vector-direction forward mode for SSTEMR (restore D,E between directions).
!  JOBZ='V': Z restored from entry snapshot each direction (see DSTEGR_DV header).
!
!  =====================================================================
SUBROUTINE SSTEMR_DV(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, m, w, wd, z, zd, ldz, &
     nzc, isuppz, tryrac, work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: n, il, iu, ldz, nzc, lwork, liwork, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: vl, vu
  LOGICAL, INTENT(IN) :: tryrac
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(IN) :: dd(ndir, n), ed(ndir, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  REAL, INTENT(INOUT) :: z(ldz, n)
  REAL, INTENT(OUT) :: zd(ndir, ldz, n)
  INTEGER :: isuppz(2*n)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  INTEGER :: idir, i, j
  REAL :: d0(n), e0(n)
  REAL, DIMENSION(:, :), ALLOCATABLE :: z_save
  LOGICAL, EXTERNAL :: LSAME
  REAL, DIMENSION(:, :), ALLOCATABLE :: zd_tmp
  REAL :: dd_tmp(n), ed_tmp(n), wd_tmp(n)

  EXTERNAL :: SSTEMR_D, SLACPY

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  d0(1:n) = d(1:n)
  e0(1:n) = e(1:n)

  IF (LSAME(jobz, 'V')) THEN
    ALLOCATE(z_save(ldz, n))
    CALL SLACPY('A', ldz, n, z, ldz, z_save, ldz)
  END IF
  ALLOCATE(zd_tmp(ldz, n))

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    d(1:n) = d0
    e(1:n) = e0
    IF (LSAME(jobz, 'V')) THEN
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL SSTEMR_D(jobz, range, n, d, dd(1, 1), e, ed(1, 1), vl, vu, il, iu, m, w, &
         wd_tmp, z, zd_tmp, ldz, nzc, isuppz, tryrac, work, workd(1, 1), &
         lwork, iwork, liwork, info)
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
    e(1:n) = e0
    dd_tmp(1:n) = dd(idir, 1:n)
    ed_tmp(1:n) = ed(idir, 1:n)
    IF (LSAME(jobz, 'V')) THEN
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL SSTEMR_D(jobz, range, n, d, dd_tmp, e, ed_tmp, vl, vu, il, iu, m, w, &
         wd_tmp, z, zd_tmp, ldz, nzc, isuppz, tryrac, work, workd(1, idir), &
         lwork, iwork, liwork, info)
    IF (info /= 0 .OR. m == 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)
      RETURN
    END IF
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, n
      DO i = 1, ldz
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
  IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)

END SUBROUTINE SSTEMR_DV
