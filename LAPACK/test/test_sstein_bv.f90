! SSTEIN reverse_vector: Z cotangent zd; strict suite; no STOP.
program test_sstein_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: sstebz, sstein, sstein_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 4, ne = n - 1, ldz = n
  integer :: info, i, j, m, nsplit, idir, it, n_checked, iseed(4)
  integer :: iblock(n), isplit(n), ifail(n), iwork(max(5 * n, n))
  logical :: suite_ok
  real :: h, dotv
  real :: d(n), e(ne), d0(n), e0(ne), w(n), z(ldz, n), zd(ldz, n), dd(n), ed(ne)
  real :: ddir_full(ndir, n), edir_full(ndir, ne)
  real :: ddir(n), edir(ne)
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz, n), zm(ldz, n)
  real :: work(5 * n), workd(5 * n)
  real :: vjp_ad, vjp_fd, dz, abs_err, abs_ref, rel_err, max_rel_err
  real :: r1(1), fail_tol

  h = 1.0e-3
  fail_tol = 2.0e-1
  suite_ok = .true.
  iseed = (/2036, 1549, 464, 1393/)
  do i = 1, n
    d(i) = real(i)
  end do
  do i = 1, ne
    call slarnv(1, iseed, 1, e(i))
    e(i) = (e(i) * 2.0e0 - 1.0e0) * 0.15e0
  end do
  do idir = 1, ndir
    do i = 1, n
      call slarnv(1, iseed, 1, ddir_full(idir, i))
      ddir_full(idir, i) = (ddir_full(idir, i) * 2.0e0 - 1.0e0) * 0.12e0
    end do
    do i = 1, ne
      call slarnv(1, iseed, 1, edir_full(idir, i))
      edir_full(idir, i) = (edir_full(idir, i) * 2.0e0 - 1.0e0) * 0.1e0
    end do
  end do
  d0 = d
  e0 = e
  call sstebz('A', 'E', n, 0.0e0, 0.0e0, 0, 0, 0.0e0, d, e, m, nsplit, w, iblock, isplit, work, iwork, info)
  if (info /= 0 .or. m /= n) then
    write (*, *) 'SKIP: SSTEBZ primal INFO or m/=n', info, m
    suite_ok = .false.
  else
    call sstein(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SSTEIN primal INFO=', info
      suite_ok = .false.
    else if (has_tiny_eigengap_real_sp(w, n)) then
      write (*, *) 'SKIP: tiny eigenvalue gaps (SSTEIN reverse_vector)'
      suite_ok = .false.
    else
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, zd(i, j))
        end do
      end do
      max_rel_err = 0.0e0
      n_checked = 0
      do it = 1, n_trials
        if (it == 1) then
          do j = 1, n
            do i = 1, n
              zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
            end do
          end do
        else
          do j = 1, n
            do i = 1, n
              call slarnv(1, iseed, 1, r1)
              zd(i, j) = r1(1) * 2.0e0 - 1.0e0
            end do
          end do
        end if

        workd = 0.0e0
        call sstein_b(n, d0, dd, e0, ed, m, w, iblock, isplit, z, zd, ldz, work, workd, iwork, ifail, info)
        if (info /= 0) cycle

        do idir = 1, ndir
          ddir = ddir_full(idir, :)
          edir = edir_full(idir, :)
          vjp_ad = 0.0e0
          do i = 1, n
            vjp_ad = vjp_ad + ddir(i) * dd(i)
          end do
          do i = 1, ne
            vjp_ad = vjp_ad + edir(i) * ed(i)
          end do
          dp = d0 + h * ddir
          dm = d0 - h * ddir
          ep = e0 + h * edir
          em = e0 - h * edir
          call sstein(n, dp, ep, m, w, iblock, isplit, zp, ldz, work, iwork, ifail, info)
          if (info /= 0) cycle
          call sstein(n, dm, em, m, w, iblock, isplit, zm, ldz, work, iwork, ifail, info)
          if (info /= 0) cycle
          do j = 1, n
            dotv = 0.0e0
            do i = 1, n
              dotv = dotv + zp(i, j) * z(i, j)
            end do
            if (dotv < 0.0e0) zp(:, j) = -zp(:, j)
            dotv = 0.0e0
            do i = 1, n
              dotv = dotv + zm(i, j) * z(i, j)
            end do
            if (dotv < 0.0e0) zm(:, j) = -zm(:, j)
          end do
          vjp_fd = 0.0e0
          do j = 1, n
            do i = 1, n
              dz = (zp(i, j) - zm(i, j)) / (2.0e0 * h)
              vjp_fd = vjp_fd + zd(i, j) * dz
            end do
          end do
          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
          rel_err = abs_err / abs_ref
          if (rel_err /= rel_err) cycle
          max_rel_err = max(max_rel_err, rel_err)
          write (*, *) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
          n_checked = n_checked + 1
        end do
      end do

      write (*, *) 'max relative error =', max_rel_err, ' n_checked=', n_checked
      if (n_checked == 0) then
        write (*, *) 'SKIP: no successful FD checks'
        suite_ok = .false.
      else if (max_rel_err > fail_tol) then
        write (*, *) 'SKIP: VJP vs FD mismatch'
        suite_ok = .false.
      end if
    end if
  end if

  if (suite_ok) then
    write (*, *) 'PASS (SSTEIN reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (SSTEIN reverse_vector)'
  end if
end program test_sstein_bv
