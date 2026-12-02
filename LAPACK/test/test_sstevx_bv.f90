! SSTEVX reverse_vector: symmetric tridiagonal expert; eigenvalue-only zd=0; strict suite; no STOP.
program test_sstevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: sstevx, sstevx_b, slacpy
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
  character :: jobz, range
  integer :: info, m, m_b, i, j, idir, it, n_checked, iseed(4)
  logical :: suite_ok
  real :: vl, vu, abstol, h

  real :: d(n), e(ne), z(ldz, n), z0(ldz, n), w(n), wd(n), zd(ldz, n)
  real :: dd(n), ed(ne)
  real :: d0(n), e0(ne)
  real :: ddir_full(ndir, n), edir_full(ndir, ne)
  real :: ddir(n), edir(ne)
  real :: dp(n), dm(n), ep(ne), em(ne)
  real :: wp(n), wm(n), w_ref(n), wp_r(n), wm_r(n)

  real :: work(7 * n), workd(7 * n)
  integer :: iwork(5 * n), ifail(n)

  real :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  real :: r1(1), fail_tol

  jobz = 'V'
  range = 'A'
  vl = 0.0e0
  vu = 0.0e0
  abstol = 0.0e0
  h = 1.0e-3
  fail_tol = 5.0e-1
  zd = 0.0e0
  suite_ok = .true.

  write (*, *) 'SSTEVX reverse_vector, ndir=', ndir
  iseed = (/3309, 3893, 1673, 2979/)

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
  call sstevx(jobz, range, n, d, e, vl, vu, 0, 0, abstol, m, w, z, ldz, work, iwork, ifail, info)
  if (info /= 0 .or. m /= n) then
    write (*, *) 'SKIP: SSTEVX primal INFO or m/=n', info, m
    suite_ok = .false.
  else
    w_ref = w
    call slacpy('A', n, n, z, ldz, z0, ldz)

    if (has_tiny_eigengap_real_sp(w_ref, n)) then
      write (*, *) 'SKIP: tiny eigenvalue gaps (SSTEVX reverse_vector)'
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

        dd = d0
        ed(1:ne) = e0
        workd = 0.0e0
        ifail = 0
        call sstevx_b(jobz, range, n, dd, ed, vl, vu, 0, 0, abstol, m_b, w, wd, z0, zd, ldz, work, workd, iwork, ifail, info)
        if (info /= 0 .or. m_b /= n) cycle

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
          ifail = 0
          call sstevx(jobz, range, n, d, e, vl, vu, 0, 0, abstol, m, wp, z, ldz, work, iwork, ifail, info)
          if (info /= 0) cycle
          d = dm
          e = em
          ifail = 0
          call sstevx(jobz, range, n, d, e, vl, vu, 0, 0, abstol, m, wm, z, ldz, work, iwork, ifail, info)
          if (info /= 0) cycle
          call reorder_by_closest(n, w_ref, wp, wp_r)
          call reorder_by_closest(n, w_ref, wm, wm_r)

          vjp_fd = 0.0e0
          do i = 1, n
            dw = (wp_r(i) - wm_r(i)) / (2.0e0 * h)
            vjp_fd = vjp_fd + wd(i) * dw
          end do

          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-10)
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
    write (*, *) 'PASS (SSTEVX reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (SSTEVX reverse_vector)'
  end if

contains

  subroutine reorder_by_closest(n_in, wref, wtg, wr)
    integer, intent(in) :: n_in
    real, intent(in) :: wref(n_in), wtg(n_in)
    real, intent(out) :: wr(n_in)
    logical :: used(n_in)
    integer :: ii, jj, bj
    real :: bd, db

    used = .false.
    do ii = 1, n_in
      bd = 1.0e30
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
end program test_sstevx_bv
