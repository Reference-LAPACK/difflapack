! SSTEQR reverse_vector: eigenvalue wd only; sign-fix FD Z; strict suite; no STOP.
program test_ssteqr_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: ssteqr, ssteqr_b, slacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 6, ne = n - 1, ldz = n
  integer, parameter :: lwork = max(1, 2 * n - 2)
  character :: compz
  integer :: info, i, j, idir, it, n_checked, iseed(4)
  logical :: suite_ok
  real :: h, dotp
  real :: d(n), e(ne), z(ldz, n), w0(n), z0(ldz, n), wd(n), zd(ldz, n), dd(n), ed(ne)
  real :: d0(n), e0(ne)
  real :: ddir_full(ndir, n), edir_full(ndir, ne)
  real :: ddir(n), edir(ne)
  real :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), zp(ldz, n), zm(ldz, n)
  real :: work(lwork), workd(lwork)
  real :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  real :: r1(1), fail_tol

  compz = 'I'
  h = 1.0e-3
  fail_tol = 5.0e-2
  zd = 0.0e0
  suite_ok = .true.
  iseed = (/864, 2780, 3519, 837/)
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
  call ssteqr(compz, n, d, e, z, ldz, work, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SSTEQR primal INFO=', info
    suite_ok = .false.
  else
    w0 = d
    call slacpy('A', n, n, z, ldz, z0, ldz)

    if (has_tiny_eigengap_real_sp(w0, n)) then
      write (*, *) 'SKIP: tiny eigenvalue gaps (SSTEQR reverse_vector)'
      suite_ok = .false.
    else
      do i = 1, n
        call slarnv(1, iseed, 1, wd(i))
      end do
      max_rel_err = 0.0e0
      n_checked = 0
      do it = 1, n_trials
        if (it == 1) then
          do i = 1, n
            wd(i) = (wd(i) * 2.0e0 - 1.0e0) * 0.5e0
          end do
        else
          do i = 1, n
            call slarnv(1, iseed, 1, r1)
            wd(i) = (r1(1) * 2.0e0 - 1.0e0) * 0.5e0
          end do
        end if

        dd = 0.0e0
        ed = 0.0e0
        workd = 0.0e0
        call ssteqr_b(compz, n, dd, ed, w0, wd, z0, zd, ldz, work, workd, info)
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
          d = dp
          e = ep
          call ssteqr(compz, n, d, e, zp, ldz, work, info)
          if (info /= 0) cycle
          wp = d
          d = dm
          e = em
          call ssteqr(compz, n, d, e, zm, ldz, work, info)
          if (info /= 0) cycle
          wm = d
          do j = 1, n
            dotp = 0.0e0
            do i = 1, n
              dotp = dotp + zp(i, j) * z0(i, j)
            end do
            if (dotp < 0.0e0) zp(:, j) = -zp(:, j)
            dotp = 0.0e0
            do i = 1, n
              dotp = dotp + zm(i, j) * z0(i, j)
            end do
            if (dotp < 0.0e0) zm(:, j) = -zm(:, j)
          end do
          vjp_fd = 0.0e0
          do i = 1, n
            dw = (wp(i) - wm(i)) / (2.0e0 * h)
            vjp_fd = vjp_fd + wd(i) * dw
          end do
          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 0.01e0)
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
        write (*, *) 'FAIL: VJP vs FD mismatch'
        suite_ok = .false.
      end if
    end if
  end if

  if (suite_ok) then
    write (*, *) 'PASS (SSTEQR reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (SSTEQR reverse_vector)'
  end if
end program test_ssteqr_bv
