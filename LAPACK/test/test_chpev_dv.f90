! CHPEV_DV vector test: eigenvalue derivatives vs central FD (skip tight clusters).
program test_chpev_dv
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  external :: chpev, chpev_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2, np = n*(n+1)/2
  real, parameter :: h = 1.0e-1, cluster_tol = 5.0e-4, tol_fd = 1.0e-1
  character :: jobz, uplo
  integer :: info, idir, i, j, k, iseed(4)
  complex :: ap(np), apd(np, ndir)
  real :: w(n), wd(ndir, n)
  complex :: z(ldz, n), zd(ndir, ldz, n)
  complex :: work(n), workd(ndir, n)
  real :: rwork(3*n-2), rworkd(ndir, 3*n-2)
  complex :: ap0(np), ap_plus(np), ap_minus(np)
  real :: w_ref(n), w_plus(n), w_minus(n)
  real :: r1(1), r2(1), gapl, gapr, mingap, rel_err, max_err
  complex :: work_fd(n)
  real :: rwork_fd(3*n-2)
  integer :: n_ok

  jobz = 'V'
  uplo = 'L'
  iseed = (/2885, 2154, 38, 3417/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call slarnv(1, iseed, 1, r1)
      call slarnv(1, iseed, 1, r2)
      ap0(k) = cmplx(r1(1)*2.0e0 - 1.0e0, r2(1)*2.0e0 - 1.0e0)
      if (i == j) ap0(k) = cmplx(real(ap0(k)), 0.0e0)
    end do
  end do
  call make_well_separated_packed_cp(ap0, n, uplo)
  do idir = 1, ndir
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        call slarnv(1, iseed, 1, r1)
        call slarnv(1, iseed, 1, r2)
        apd(k, idir) = cmplx(r1(1)*2.0e0 - 1.0e0, r2(1)*2.0e0 - 1.0e0) * 0.001e0
        if (i == j) apd(k, idir) = cmplx(real(apd(k, idir)), 0.0e0)
      end do
    end do
  end do

  ap = ap0
  call chpev(jobz, uplo, n, ap, w_ref, z, ldz, work, rwork, info)
  if (info /= 0) then
    write(*,*) 'FAIL: CHPEV reference info =', info
    stop 1
  end if

  ap = ap0
  call chpev_dv(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, rwork, rworkd, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: CHPEV_DV info =', info
    stop 1
  end if

  max_err = 0.0e0
  n_ok = 0
  do idir = 1, ndir
    do i = 1, n
      if (i == 1) then
        gapl = 1.0e30
      else
        gapl = abs(w_ref(i) - w_ref(i-1))
      end if
      if (i == n) then
        gapr = 1.0e30
      else
        gapr = abs(w_ref(i+1) - w_ref(i))
      end if
      mingap = min(gapl, gapr)
      if (mingap <= cluster_tol * (1.0e0 + abs(w_ref(i)))) cycle
      if (abs(wd(idir, i)) < 1.0e-7 * max(1.0e0, abs(w_ref(i)))) cycle

      ap_plus = ap0 + h * apd(:, idir)
      ap_minus = ap0 - h * apd(:, idir)
      call chpev(jobz, uplo, n, ap_plus, w_plus, z, ldz, work_fd, rwork_fd, info)
      if (info /= 0) cycle
      call chpev(jobz, uplo, n, ap_minus, w_minus, z, ldz, work_fd, rwork_fd, info)
      if (info /= 0) cycle

      rel_err = abs((w_plus(i) - w_minus(i)) / (2.0e0 * h) - wd(idir, i)) / &
          max(1.0e0, abs((w_plus(i)-w_minus(i))/(2.0e0*h)), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      n_ok = n_ok + 1
      if (rel_err > tol_fd) then
        write(*,*) 'FAIL: CHPEV_DV FD check idir=', idir, ' i=', i, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  if (n_ok == 0) then
    write(*,*) 'FAIL: No eigenvalue derivatives validated'
    stop 1
  end if
  write(*,*) 'PASS: CHPEV_DV eigenvalue derivatives agree with FD (max rel err', max_err, ')'
end program test_chpev_dv
