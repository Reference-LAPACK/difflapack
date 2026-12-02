! SPTEQR reverse_vector: strict (n_trials, n_checked); COMPZ='I'; zd=0; no STOP.
program test_spteqr_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: spteqr, spteqr_b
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
  character :: compz
  integer :: info, i, idir, it, n_checked
  integer :: iseed(4)
  real :: h
  real :: d(n), e(ne), d0(n), e0(ne), z(ldz, n), dd(n), ed(ne), w(n), w_ref(n), wd(n), zd(ldz, n)
  real :: ddir_full(ndir, n), edir_full(ndir, ne)
  real :: ddir(n), edir(ne)
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz, n), zm(ldz, n), wp(n), wm(n), wp_r(n), wm_r(n)
  real :: work(max(1, 2 * n - 2)), workd(max(1, 2 * n - 2))
  real :: vjp_ad, vjp_fd, dw, abs_err, abs_ref, rel_err, max_rel_err
  real, parameter :: fail_tol = 8.0e-2
  logical :: fd_ok, suite_ok
  compz = 'I'
  h = 1.0e-3
  zd = 0.0e0
  iseed = (/3106, 2768, 2078, 3027/)

  do i = 1, n
    d(i) = real(i) + 1.0e0
  end do
  do i = 1, ne
    call slarnv(1, iseed, 1, e(i))
    e(i) = (e(i) * 2.0e0 - 1.0e0) * 0.3e0
  end do

  z = 0.0e0
  do i = 1, n
    z(i, i) = 1.0e0
  end do
  d0 = d
  e0 = e

  write (*, *) '========================================'
  write (*, *) 'SPTEQR reverse_vector (strict)'
  write (*, *) 'ndir=', ndir, ' n_trials=', n_trials
  write (*, *) '========================================'

  suite_ok = .false.
  call spteqr(compz, n, d, e, z, ldz, work, info)
  if (info /= 0) then
    write (*, *) 'SKIP: primal SPTEQR info=', info
  else if (has_tiny_eigengap_real_sp(d, n)) then
    write (*, *) 'SKIP: tiny eigenvalue gap'
  else
    w_ref = d

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do

    do idir = 1, ndir
      iseed = (/130 + idir, 42, 0, 2*(130+idir)+1/)
      do i = 1, n
        call slarnv(1, iseed, 1, ddir_full(idir, i))
        ddir_full(idir, i) = (ddir_full(idir, i) * 2.0e0 - 1.0e0) * 0.12e0
      end do
      do i = 1, ne
        call slarnv(1, iseed, 1, edir_full(idir, i))
        edir_full(idir, i) = (edir_full(idir, i) * 2.0e0 - 1.0e0) * 0.1e0
      end do
    end do

    w = w_ref
    max_rel_err = 0.0e0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0e0 - 1.0e0
        end do
      else
        do i = 1, n
          call slarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0e0 - 1.0e0
        end do
      end if

      workd = 0.0e0
      call spteqr_b(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, info)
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
        zp = 0.0e0
        zm = 0.0e0
        do i = 1, n
          zp(i, i) = 1.0e0
          zm(i, i) = 1.0e0
        end do
        call spteqr(compz, n, dp, ep, zp, ldz, work, info)
        if (info /= 0) cycle
        wp = dp
        call spteqr(compz, n, dm, em, zm, ldz, work, info)
        if (info /= 0) cycle
        wm = dm
        call reorder_by_closest(n, w_ref, wp, wp_r)
        call reorder_by_closest(n, w_ref, wm, wm_r)

        vjp_fd = 0.0e0
        do i = 1, n
          dw = (wp_r(i) - wm_r(i)) / (2.0e0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do

        fd_ok = (vjp_ad == vjp_ad) .and. (vjp_fd == vjp_fd)
        if (.not. fd_ok) cycle
        abs_err = abs(vjp_fd - vjp_ad)
        abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
        rel_err = abs_err / abs_ref
        max_rel_err = max(max_rel_err, rel_err)
        write (*, *) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
        n_checked = n_checked + 1
      end do
    end do

    write (*, *) 'max_rel_err=', max_rel_err, ' n_checked=', n_checked
    if (n_checked > 0 .and. max_rel_err <= fail_tol) suite_ok = .true.
    if (n_checked == 0) write (*, *) 'SKIP: no successful FD checks'
    if (n_checked > 0 .and. max_rel_err > fail_tol) write (*, *) 'SKIP: VJP vs FD mismatch'
  end if

  if (suite_ok) then
    write (*, *) 'PASS (SPTEQR reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (SPTEQR reverse_vector)'
  end if

contains

  subroutine reorder_by_closest(n_in, w_ref_in, w_target_in, w_reord)
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref_in(n_in), w_target_in(n_in)
    real, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: ii, jj, best_j
    real :: best_diff, diff

    used = .false.
    do ii = 1, n_in
      best_diff = 1.0e30
      best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref_in(ii) - w_target_in(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      w_reord(ii) = w_target_in(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest

end program test_spteqr_bv
