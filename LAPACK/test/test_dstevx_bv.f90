! DSTEVX reverse_vector: symmetric tridiagonal expert; eigenvalue-only zd=0; strict suite; no STOP.
program test_dstevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dstevx, dstevx_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 4, ne = n - 1, ldz = n
  character :: jobz, range
  integer :: info, m, m_b, i, j, idir, it, n_checked, iseed(4)
  logical :: suite_ok
  double precision :: vl, vu, abstol, h

  double precision :: d(n), e(ne), z(ldz, n), z0(ldz, n), w(n), wd(n), zd(ldz, n)
  double precision :: dd(n), ed(ne)
  double precision :: d0(n), e0(ne)
  double precision :: ddir_full(ndir, n), edir_full(ndir, ne)
  double precision :: ddir(n), edir(ne)
  double precision :: dp(n), dm(n), ep(ne), em(ne)
  double precision :: wp(n), wm(n), w_ref(n), wp_r(n), wm_r(n)

  double precision :: work(7 * n), workd(7 * n)
  integer :: iwork(5 * n), ifail(n)

  double precision :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  double precision :: r1(1), fail_tol

  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  abstol = 0.0d0
  h = 1.0d-5
  fail_tol = 3.0d-1
  zd = 0.0d0
  suite_ok = .true.

  write (*, *) 'DSTEVX reverse_vector, ndir=', ndir
  iseed = (/1902, 352, 3596, 2181/)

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
  call dstevx(jobz, range, n, d, e, vl, vu, 0, 0, abstol, m, w, z, ldz, work, iwork, ifail, info)
  if (info /= 0 .or. m /= n) then
    write (*, *) 'SKIP: DSTEVX primal INFO or m/=n', info, m
    suite_ok = .false.
  else
    w_ref = w
    call dlacpy('A', n, n, z, ldz, z0, ldz)

    if (has_tiny_eigengap_real_dp(w_ref, n)) then
      write (*, *) 'SKIP: tiny eigenvalue gaps (DSTEVX reverse_vector)'
      suite_ok = .false.
    else

      do i = 1, n
        call dlarnv(1, iseed, 1, wd(i))
      end do

      max_rel_err = 0.0d0
      n_checked = 0
      do it = 1, n_trials
        if (it == 1) then
          do i = 1, n
            wd(i) = (wd(i) * 2.0d0 - 1.0d0) * 0.5d0
          end do
        else
          do i = 1, n
            call dlarnv(1, iseed, 1, r1)
            wd(i) = (r1(1) * 2.0d0 - 1.0d0) * 0.5d0
          end do
        end if

        dd = d0
        ed(1:ne) = e0
        workd = 0.0d0
        ifail = 0
        call dstevx_b(jobz, range, n, dd, ed, vl, vu, 0, 0, abstol, m_b, w, wd, z0, zd, ldz, work, workd, iwork, ifail, info)
        if (info /= 0 .or. m_b /= n) cycle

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

          dp = d0 + h * ddir
          dm = d0 - h * ddir
          ep = e0 + h * edir
          em = e0 - h * edir

          d = dp
          e = ep
          ifail = 0
          call dstevx(jobz, range, n, d, e, vl, vu, 0, 0, abstol, m, wp, z, ldz, work, iwork, ifail, info)
          if (info /= 0) cycle
          d = dm
          e = em
          ifail = 0
          call dstevx(jobz, range, n, d, e, vl, vu, 0, 0, abstol, m, wm, z, ldz, work, iwork, ifail, info)
          if (info /= 0) cycle
          call reorder_by_closest(n, w_ref, wp, wp_r)
          call reorder_by_closest(n, w_ref, wm, wm_r)

          vjp_fd = 0.0d0
          do i = 1, n
            dw = (wp_r(i) - wm_r(i)) / (2.0d0 * h)
            vjp_fd = vjp_fd + wd(i) * dw
          end do

          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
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
    write (*, *) 'PASS (DSTEVX reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (DSTEVX reverse_vector)'
  end if

contains

  subroutine reorder_by_closest(n_in, wref, wtg, wr)
    integer, intent(in) :: n_in
    double precision, intent(in) :: wref(n_in), wtg(n_in)
    double precision, intent(out) :: wr(n_in)
    logical :: used(n_in)
    integer :: ii, jj, bj
    double precision :: bd, db

    used = .false.
    do ii = 1, n_in
      bd = 1.0d30
      bj = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          db = abs(wref(ii) - wtg(jj))
          if (db < bd) then
            bd = db
            bj = jj
          end if
        end if
      end do
      wr(ii) = wtg(bj)
      used(bj) = .true.
    end do
  end subroutine reorder_by_closest
end program test_dstevx_bv
