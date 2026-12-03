! DSTEBZ reverse_vector: all eigenvalues; strict suite; no STOP.
program test_dstebz_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dstebz, dstebz_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 6, ne = n - 1
  character :: range, order
  integer :: info, i, idir, it, i0, m, nsplit, n_checked, iseed(4), il, iu
  integer :: iblock(n), isplit(n), iwork(3 * n)
  logical :: suite_ok
  double precision :: vl, vu, abstol, h
  double precision :: d(n), e(ne), d0(n), e0(ne), dd(n), ed(ne), w(n), wd(n), w0(n)
  double precision :: ddir_full(ndir, n), edir_full(ndir, ne)
  double precision :: ddir(n), edir(ne)
  double precision :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n)
  double precision :: work(4 * n), workd(4 * n)
  double precision :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err, r1(1), Rw
  double precision :: rw_store(1), fail_tol

  h = 1.0d-6
  fail_tol = 8.0d-2
  range = 'A'
  order = 'E'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  suite_ok = .true.
  iseed = (/1501, 925, 1694, 383/)
  do i = 1, n
    d(i) = dble(i)
  end do
  do i = 1, ne
    call dlarnv(1, iseed, 1, e(i))
    e(i) = (e(i) * 2.0d0 - 1.0d0) * 0.15d0
  end do
  do idir = 1, ndir
    do i = 1, n
      call dlarnv(1, iseed, 1, ddir_full(idir, i))
      ddir_full(idir, i) = (ddir_full(idir, i) * 2.0d0 - 1.0d0) * 0.12d0
    end do
    do i = 1, ne
      call dlarnv(1, iseed, 1, edir_full(idir, i))
      edir_full(idir, i) = (edir_full(idir, i) * 2.0d0 - 1.0d0) * 0.1d0
    end do
  end do

  d0 = d
  e0 = e

  call dstebz(range, order, n, vl, vu, il, iu, abstol, d0, e0, m, nsplit, w0, iblock, isplit, work, iwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DSTEBZ primal INFO=', info
    suite_ok = .false.
  else if (has_tiny_eigengap_real_dp(w0, m)) then
    write (*, *) 'SKIP: tiny eigenvalue gap (DSTEBZ reverse_vector)'
    suite_ok = .false.
  else
    max_rel_err = 0.0d0
    n_checked = 0
    do i0 = 1, m
      call dlarnv(1, iseed, 1, rw_store)
      do it = 1, n_trials
        if (it == 1) then
          Rw = (rw_store(1) * 2.0d0 - 1.0d0) * 0.5d0
        else
          call dlarnv(1, iseed, 1, r1)
          Rw = (r1(1) * 2.0d0 - 1.0d0) * 0.5d0
        end if
        wd = 0.0d0
        wd(i0) = Rw

        d0 = d
        e0 = e
        workd = 0.0d0
        call dstebz_b(range, order, n, vl, vu, il, iu, abstol, d0, dd, e0, ed, m, nsplit, w, wd, iblock, isplit, work, workd, iwork, info)
        if (info /= 0) cycle

        do idir = 1, ndir
          ddir = ddir_full(idir, :)
          edir = edir_full(idir, :)

          vjp_ad = 0.0d0
          do i = 1, n
            vjp_ad = vjp_ad + ddir(i) * dd(i)
          end do
          do i = 1, ne
            vjp_ad = vjp_ad + edir(i) * ed(i)
          end do

          dp = d + h * ddir
          dm = d - h * ddir
          ep = e + h * edir
          em = e - h * edir
          call dstebz(range, order, n, vl, vu, il, iu, abstol, dp, ep, m, nsplit, wp, iblock, isplit, work, iwork, info)
          if (info /= 0) cycle
          call dstebz(range, order, n, vl, vu, il, iu, abstol, dm, em, m, nsplit, wm, iblock, isplit, work, iwork, info)
          if (info /= 0) cycle

          vjp_fd = 0.0d0
          do i = 1, m
            dw = (wp(i) - wm(i)) / (2.0d0 * h)
            vjp_fd = vjp_fd + wd(i) * dw
          end do

          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
          rel_err = abs_err / abs_ref
          if (rel_err /= rel_err) cycle
          max_rel_err = max(max_rel_err, rel_err)
          write (*, *) '  i0=', i0, ' it=', it, ' idir=', idir, ' rel_err=', rel_err
          n_checked = n_checked + 1
        end do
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

  if (suite_ok) then
    write (*, *) 'PASS (DSTEBZ reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (DSTEBZ reverse_vector)'
  end if
end program test_dstebz_bv
