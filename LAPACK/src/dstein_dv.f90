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

  INTEGER :: idir, i
  DOUBLE PRECISION, ALLOCATABLE :: d_base(:), e_base(:), d_work(:), e_work(:)
  EXTERNAL :: DSTEIN_D

  ALLOCATE(d_base(n), e_base(n), d_work(n), e_work(n))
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
    CALL DSTEIN_D(n, d_work, dd(idir, 1), e_work, ed(idir, 1), m, w, wd(idir, 1), iblock, isplit, z, zd(idir, 1, 1), ldz, &
        work, workd(idir, 1), iwork, ifail, info)
  END DO
  DEALLOCATE(d_base, e_base, d_work, e_work)

END SUBROUTINE DSTEIN_DV
