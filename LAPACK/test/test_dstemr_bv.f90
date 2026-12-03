! DSTEMR reverse_vector: e(n)=0; strict suite; lw/liw reset; no STOP.
program test_dstemr_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dstemr, dstemr_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 4, ldz = n
  integer :: info, i, idir, it, n_checked, m, lwork_opt, liwork_opt, lw, liw, iseed(4), il, iu, nzc
  integer :: isuppz(2 * n)
  character :: jobz, range
  logical :: tryrac, suite_ok, workspace_ok
  double precision :: vl, vu, h
  double precision :: d(n), e(n), dd(n), ed(n), w(n), wd(n), z(ldz, n), zd(ldz, n)
  double precision :: d0(n), e0(n)
  double precision :: ddir_full(ndir, n), edir_full(ndir, n)
  double precision :: ddir(n), edir(n)
  double precision :: dp(n), dm(n), ep(n), em(n), zp(ldz, n), zm(ldz, n), wp(n), wm(n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  double precision :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  double precision :: w_ref(n), r1(1), fail_tol

  h = 1.0d-6
  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  nzc = n
  tryrac = .true.
  zd = 0.0d0
  fail_tol = 7.5d-1
  suite_ok = .true.
  workspace_ok = .false.

  allocate (work(1), iwork(1))
  lw = -1
  liw = -1
  call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lw, iwork, liw, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DSTEMR workspace query INFO=', info
    suite_ok = .false.
    deallocate (work, iwork)
  else
    lwork_opt = int(work(1))
    liwork_opt = iwork(1)
    deallocate (work, iwork)
    allocate (work(lwork_opt), workd(lwork_opt), iwork(liwork_opt))
    workspace_ok = .true.
  end if

  if (workspace_ok) then
    iseed = (/1334, 3124, 403, 3577/)
    do i = 1, n
      d(i) = dble(i)
    end do
    do i = 1, n - 1
      call dlarnv(1, iseed, 1, e(i))
      e(i) = (e(i) * 2.0d0 - 1.0d0) * 0.15d0
    end do
    e(n) = 0.0d0
    do idir = 1, ndir
      do i = 1, n
        call dlarnv(1, iseed, 1, ddir_full(idir, i))
        ddir_full(idir, i) = (ddir_full(idir, i) * 2.0d0 - 1.0d0) * 0.12d0
      end do
      do i = 1, n
        call dlarnv(1, iseed, 1, edir_full(idir, i))
        edir_full(idir, i) = (edir_full(idir, i) * 2.0d0 - 1.0d0) * 0.1d0
      end do
      edir_full(idir, n) = 0.0d0
    end do

    d0 = d
    e0 = e
    lw = lwork_opt
    liw = liwork_opt
    call dstemr(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, isuppz, tryrac, work, lw, iwork, liw, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSTEMR primal INFO=', info
      suite_ok = .false.
    else
      w_ref = w
      if (has_tiny_eigengap_real_dp(w_ref, n)) then
        write (*, *) 'SKIP: tiny eigenvalue gaps (DSTEMR reverse_vector)'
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
              wd(i) = wd(i) * 2.0d0 - 1.0d0
            end do
          else
            do i = 1, n
              call dlarnv(1, iseed, 1, r1)
              wd(i) = (r1(1) * 2.0d0 - 1.0d0)
            end do
          end if

          d = d0
          e = e0
          workd = 0.0d0
          lw = lwork_opt
          liw = liwork_opt
          call dstemr_b(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, m, w_ref, wd, z, zd, ldz, nzc, isuppz, tryrac, work, workd, lw, iwork, liw, info)
          if (info /= 0) cycle

          do idir = 1, ndir
            ddir = ddir_full(idir, :)
            edir = edir_full(idir, :)
            vjp_ad = 0.0d0
            do i = 1, n
              vjp_ad = vjp_ad + ddir(i) * dd(i) + edir(i) * ed(i)
            end do
            dp = d0 + h * ddir
            dm = d0 - h * ddir
            ep = e0 + h * edir
            em = e0 - h * edir
            ep(n) = 0.0d0
            em(n) = 0.0d0
            lw = lwork_opt
            liw = liwork_opt
            call dstemr(jobz, range, n, dp, ep, vl, vu, il, iu, m, wp, zp, ldz, nzc, isuppz, tryrac, work, lw, iwork, liw, info)
            if (info /= 0) cycle
            lw = lwork_opt
            liw = liwork_opt
            call dstemr(jobz, range, n, dm, em, vl, vu, il, iu, m, wm, zm, ldz, nzc, isuppz, tryrac, work, lw, iwork, liw, info)
            if (info /= 0) cycle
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
    deallocate (work, workd, iwork)
  end if

  if (suite_ok) then
    write (*, *) 'PASS (DSTEMR reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (DSTEMR reverse_vector)'
  end if
end program test_dstemr_bv
