! DSBGV reverse_vector: strict (n_trials, w_b/z_b, n_checked, RNG sync), eigenvalue-only (zd=0); no STOP.
program test_dsbgv_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_banded_dp
  implicit none

  external :: dsbgv, dsbgv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1, ldz = n, itype = 1
  integer, parameter :: lwork_dsbgv = 3 * n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, uplo
  integer :: info, i, j, uplo_idx, iseed(4), idir, it, n_checked
  double precision :: rval(1), h

  double precision :: ab(ldab, n), bb(ldbb, n), abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  double precision :: w(n), w_b(n), wd(n), wd_mv(ndir, n), z(ldz, n), z_b(ldz, n), zd(ldz, n), zd_mv(ndir, ldz, n)
  double precision :: work(lwork_dsbgv), workd(ndir, lwork_dsbgv)

  double precision :: ab_orig(ldab, n), bb_orig(ldbb, n)
  double precision :: ab_dir_full(ndir, ldab, n), bb_dir_full(ndir, ldbb, n)

  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: bb_plus(ldbb, n), bb_minus(ldbb, n)

  double precision :: w_orig(n), w_plus(n), w_minus(n), w_plus_r(n), w_minus_r(n)
  double precision :: z_fd(ldz, n)

  double precision :: vjp_ad, vjp_fd, dw, abs_error, abs_ref, rel_err, max_rel_err
  double precision, parameter :: fail_tol = 1.0d-4
  logical :: fd_ok, suite_all, uplo_pass

  jobz = 'V'
  h = 1.0d-6
  zd = 0.0d0

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/2251, MOD(1365+(42 + uplo_idx)*7, 4096), MOD(654+(42 + uplo_idx)*13, 4096), 2*MOD(296+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = 0.0d0
    bb_orig = 0.0d0
    ab_dir_full = 0.0d0
    bb_dir_full = 0.0d0

    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          call dlarnv(1, iseed, 1, rval)
          ab_orig(1 + i - j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
          do idir = 1, ndir
            call dlarnv(1, iseed, 1, rval)
            ab_dir_full(idir, 1 + i - j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
          end do
          if (i == j) then
            call dlarnv(1, iseed, 1, rval)
            bb_orig(1, j) = 10.0d0 + abs(rval(1))
            do idir = 1, ndir
              call dlarnv(1, iseed, 1, rval)
              bb_dir_full(idir, 1, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.01d0
            end do
          end if
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j - kd), j
          call dlarnv(1, iseed, 1, rval)
          ab_orig(kd + 1 + i - j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
          do idir = 1, ndir
            call dlarnv(1, iseed, 1, rval)
            ab_dir_full(idir, kd + 1 + i - j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
          end do
          if (i == j) then
            call dlarnv(1, iseed, 1, rval)
            bb_orig(kd + 1, j) = 10.0d0 + abs(rval(1))
            do idir = 1, ndir
              call dlarnv(1, iseed, 1, rval)
              bb_dir_full(idir, kd + 1, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.01d0
            end do
          end if
        end do
      end do
    end if
    call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)

    ab = ab_orig
    bb = bb_orig
    call dsbgv(jobz, uplo, n, kd, kd, ab, ldab, bb, ldbb, w_orig, z, ldz, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSBGV primal info = ', info
    else if (has_tiny_eigengap_real_dp(w_orig, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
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
            call dlarnv(1, iseed, 1, wd(i))
            wd(i) = wd(i) * 2.0d0 - 1.0d0
          end do
        end if

        do idir = 1, ndir
          wd_mv(idir, :) = wd
          zd_mv(idir, :, :) = zd
        end do

        ab = ab_orig
        bb = bb_orig
        abd = 0.0d0
        bbd = 0.0d0
        work = 0.0d0
        workd = 0.0d0
        call dsbgv_bv(itype, jobz, uplo, n, kd, kd, ab, abd, ldab, bb, bbd, ldbb, w_b, wd_mv, z_b, zd_mv, ldz, work, workd, lwork_dsbgv, info, ndir)
        if (info /= 0) cycle

        do idir = 1, ndir
          call check_one_direction(idir, fd_ok, rel_err)
          if (.not. fd_ok) cycle
          max_rel_err = max(max_rel_err, rel_err)
          write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', rel_err
          n_checked = n_checked + 1
        end do
      end do

      write (*, *) 'UPLO=', uplo, ' max relative error =', max_rel_err, ' n_checked=', n_checked
      if (n_checked == 0) then
        write (*, *) 'SKIP UPLO=', uplo, ': no successful FD checks'
      else if (max_rel_err > fail_tol) then
        write (*, *) 'FAIL UPLO=', uplo, ': VJP vs FD mismatch'
      else
        uplo_pass = .true.
        write (*, *) 'PASS UPLO=', uplo
      end if
    end if

    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write (*, *) 'PASS (DSBGV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSBGV reverse_vector)'
  end if

contains

  subroutine check_one_direction(idir, ok, rel_out)
    integer, intent(in) :: idir
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out
    integer :: i, ii, jj

    ok = .false.
    rel_out = 0.0d0

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          vjp_ad = vjp_ad + ab_dir_full(idir, 1 + ii - jj, jj) * abd(idir, 1 + ii - jj, jj) &
              + bb_dir_full(idir, 1 + ii - jj, jj) * bbd(idir, 1 + ii - jj, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          vjp_ad = vjp_ad + ab_dir_full(idir, kd + 1 + ii - jj, jj) * abd(idir, kd + 1 + ii - jj, jj) &
              + bb_dir_full(idir, kd + 1 + ii - jj, jj) * bbd(idir, kd + 1 + ii - jj, jj)
        end do
      end do
    end if

    ab_plus = ab_orig + h * ab_dir_full(idir, :, :)
    ab_minus = ab_orig - h * ab_dir_full(idir, :, :)
    bb_plus = bb_orig + h * bb_dir_full(idir, :, :)
    bb_minus = bb_orig - h * bb_dir_full(idir, :, :)

    if (uplo == 'L') then
      do i = 1, n
        if (bb_plus(1, i) <= 0.1d0) bb_plus(1, i) = 0.1d0
        if (bb_minus(1, i) <= 0.1d0) bb_minus(1, i) = 0.1d0
      end do
    else
      do i = 1, n
        if (bb_plus(kd + 1, i) <= 0.1d0) bb_plus(kd + 1, i) = 0.1d0
        if (bb_minus(kd + 1, i) <= 0.1d0) bb_minus(kd + 1, i) = 0.1d0
      end do
    end if

    z_fd = 0.0d0
    call dsbgv(jobz, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_fd, ldz, work, info)
    if (info /= 0) return
    z_fd = 0.0d0
    call dsbgv(jobz, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_fd, ldz, work, info)
    if (info /= 0) return

    call reorder_by_closest(n, w_orig, w_plus, w_plus_r)
    call reorder_by_closest(n, w_orig, w_minus, w_minus_r)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus_r(i) - w_minus_r(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_out = abs_error / abs_ref
    ok = .true.
  end subroutine check_one_direction

  subroutine reorder_by_closest(n_in, w_ref_in, w_target_in, w_reord_out)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref_in(n_in), w_target_in(n_in)
    double precision, intent(out) :: w_reord_out(n_in)
    logical :: used(n_in)
    integer :: ii, jj, best_j
    double precision :: best_diff, diff

    used = .false.
    do ii = 1, n_in
      best_diff = 1.0d30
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
      w_reord_out(ii) = w_target_in(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest

end program test_dsbgv_bv
