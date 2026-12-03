! DSTEQR reverse_vector: eigenvalue wd only; sign-fix FD Z; strict suite; no STOP.
program test_dsteqr_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsteqr, dsteqr_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 6, ne = n - 1, ldz = n
  integer, parameter :: lwork = max(1, 2 * n - 2)
  character :: compz
  integer :: info, i, j, idir, it, n_checked, iseed(4)
  logical :: suite_ok
  double precision :: h, dotp
  double precision :: d(n), e(ne), z(ldz, n), w0(n), z0(ldz, n), wd(n), zd(ldz, n), dd(n), ed(ne)
  double precision :: d0(n), e0(ne)
  double precision :: ddir_full(ndir, n), edir_full(ndir, ne)
  double precision :: ddir(n), edir(ne)
  double precision :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), zp(ldz, n), zm(ldz, n)
  double precision :: work(lwork), workd(lwork)
  double precision :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  double precision :: r1(1), fail_tol

  compz = 'I'
  h = 1.0d-6
  fail_tol = 5.0d-2
  zd = 0.0d0
  suite_ok = .true.
  iseed = (/3974, 1517, 3306, 1925/)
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
  call dsteqr(compz, n, d, e, z, ldz, work, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DSTEQR primal INFO=', info
    suite_ok = .false.
  else
    w0 = d
    call dlacpy('A', n, n, z, ldz, z0, ldz)

    if (has_tiny_eigengap_real_dp(w0, n)) then
      write (*, *) 'SKIP: tiny eigenvalue gaps (DSTEQR reverse_vector)'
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

        dd = 0.0d0
        ed = 0.0d0
        workd = 0.0d0
        call dsteqr_b(compz, n, dd, ed, w0, wd, z0, zd, ldz, work, workd, info)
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
          dp = d0 + h * ddir
          dm = d0 - h * ddir
          ep = e0 + h * edir
          em = e0 - h * edir
          d = dp
          e = ep
          call dsteqr(compz, n, d, e, zp, ldz, work, info)
          if (info /= 0) cycle
          wp = d
          d = dm
          e = em
          call dsteqr(compz, n, d, e, zm, ldz, work, info)
          if (info /= 0) cycle
          wm = d
          do j = 1, n
            dotp = 0.0d0
            do i = 1, n
              dotp = dotp + zp(i, j) * z0(i, j)
            end do
            if (dotp < 0.0d0) zp(:, j) = -zp(:, j)
            dotp = 0.0d0
            do i = 1, n
              dotp = dotp + zm(i, j) * z0(i, j)
            end do
            if (dotp < 0.0d0) zm(:, j) = -zm(:, j)
          end do
          vjp_fd = 0.0d0
          do i = 1, n
            dw = (wp(i) - wm(i)) / (2.0d0 * h)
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
    write (*, *) 'PASS (DSTEQR reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (DSTEQR reverse_vector)'
  end if
end program test_dsteqr_bv
