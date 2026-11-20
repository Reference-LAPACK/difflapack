!  DSTEIN_DV: vector forward mode — each DSTEIN_D calls DSTEIN, which overwrites D and E.
!  Snapshot tridiagonal once; run each direction on workspace copies so D/E stay consistent
!  and callers may supply E with only N-1 meaningful entries (E(N) is LAPACK workspace).
!
!  =====================================================================
SUBROUTINE DSTEIN_DV(n, d, dd, e, ed, m, w, wd, iblock, isplit, z, zd, ldz, &
     work, workd, iwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, ldz, m, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: iblock(m), isplit(n)
  INTEGER, INTENT(OUT) :: ifail(m)
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: dd(ndir, n), ed(ndir, n-1)
  DOUBLE PRECISION, INTENT(IN) :: w(m), wd(ndir, m)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, m), zd(ndir, m, ldz)
  DOUBLE PRECISION :: work(5*n), workd(ndir, 5*n)
  INTEGER :: iwork(n)

  INTEGER :: idir, i, j
  DOUBLE PRECISION, ALLOCATABLE :: d_base(:), e_base(:), d_work(:), e_work(:)
  DOUBLE PRECISION :: dd_tmp(n), ed_tmp(max(1, n-1)), wd_tmp(m)
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: zd_tmp
  DOUBLE PRECISION :: workd_tmp(5*n)
  EXTERNAL :: DSTEIN_D

  ALLOCATE(d_base(n), e_base(n), d_work(n), e_work(n))
  ALLOCATE(zd_tmp(m, ldz))
  DO i = 1, n
    d_base(i) = d(i)
  END DO
  DO i = 1, n - 1
    e_base(i) = e(i)
  END DO
  e_base(n) = 0.0D0

  DO idir = 1, ndir
    d_work(1:n) = d_base(1:n)
    e_work(1:n - 1) = e_base(1:n - 1)
    e_work(n) = e_base(n)
    dd_tmp(1:n) = dd(idir, 1:n)
    ed_tmp(1:n-1) = ed(idir, 1:n-1)
    wd_tmp(1:m) = wd(idir, 1:m)
    workd_tmp(1:5*n) = workd(idir, 1:5*n)
    CALL DSTEIN_D(n, d_work, dd_tmp, e_work, ed_tmp, m, w, wd_tmp, iblock, isplit, z, zd_tmp, ldz, &
        work, workd_tmp, iwork, ifail, info)
    DO j = 1, ldz
      DO i = 1, m
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(d_base, e_base, d_work, e_work, zd_tmp)

END SUBROUTINE DSTEIN_DV
