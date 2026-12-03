! CHBGV reverse_vector: generalized Hermitian band; eigenvalue-only; strict suite; no STOP.
program test_chbgv_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp, make_well_separated_banded_cp
  implicit none

  external :: chbgv, chbgv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, uplo
  integer :: info
  integer :: ka, kb

  integer :: i, j, uplo_idx, idir, it, n_checked, iseed(4)
  logical :: suite_all, uplo_pass
  real :: rval1(1), rval2(1)
  real, parameter :: h = 1.0e-3

  complex :: ab(ldab, n), bb(ldbb, n)
  complex :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  complex :: z(ldz, n), zd(ldz, n), zd_mv(ndir, ldz, n)

  real :: w(n), wd(n), wd_mv(ndir, n)

  integer :: lwork, lrwork
  complex, allocatable :: work(:), workd(:, :)
  real, allocatable :: rwork(:)

  complex, allocatable :: z_fd(:, :)
  complex :: ab_orig(ldab, n), bb_orig(ldbb, n)
  complex :: ab_dir_full(ndir, ldab, n), bb_dir_full(ndir, ldbb, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  real :: w_plus(n), w_minus(n)
  real :: w_ref(n), w_plus_reord(n), w_minus_reord(n)

  real :: vjp_ad, vjp_fd, dw
  real :: abs_error, abs_reference, rel_err, max_rel_err
  real, parameter :: fail_tol = 1.0e-1

  jobz = 'V'
  uplo = 'L'
  ka = kd
  kb = kd

  lwork = 8 * n
  lrwork = 8 * n
  allocate (work(lwork), workd(ndir, lwork), rwork(lrwork))
  allocate (z_fd(n, n))

  work = (0.0e0, 0.0e0)
  workd = (0.0e0, 0.0e0)
  rwork = 0.0e0
  zd = (0.0e0, 0.0e0)

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/1842, MOD(1641+(42 + uplo_idx)*7, 4096), MOD(2398+(42 + uplo_idx)*13, 4096), 2*MOD(1283+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0e0, 0.0e0)
    bb_orig = (0.0e0, 0.0e0)

    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ab_orig(1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bb_orig(1 + i - j, j) = cmplx(3.0 + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            ab_orig(1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            bb_orig(1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02, (rval2(1) * 2.0 - 1.0) * 0.02)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j - kd), j
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ab_orig(kd + 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bb_orig(kd + 1 + i - j, j) = cmplx(3.0 + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            ab_orig(kd + 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            bb_orig(kd + 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02, (rval2(1) * 2.0 - 1.0) * 0.02)
          end if
        end do
      end do
    end if
    call make_well_separated_banded_cp(ab_orig, ldab, n, kd, uplo)

    ab = ab_orig
    bb = bb_orig
    work = (0.0e0, 0.0e0)
    rwork = 0.0e0
    z = (0.0e0, 0.0e0)
    call chbgv(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w_ref, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': CHBGV primal info = ', info
    else if (has_tiny_eigengap_real_sp(w_ref, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    ab_dir_full = (0.0e0, 0.0e0)
    bb_dir_full = (0.0e0, 0.0e0)
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j, min(n, j + kd)
            if (i == j) then
              call slarnv(1, iseed, 1, rval1)
              ab_dir_full(idir, 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, 0.0)
            else
              call slarnv(1, iseed, 1, rval1)
              call slarnv(1, iseed, 1, rval2)
              ab_dir_full(idir, 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
            end if
          end do
        end do
        do i = 1, n
          call slarnv(1, iseed, 1, rval1)
          bb_dir_full(idir, 1, i) = cmplx((rval1(1) * 2.0 - 1.0) * 0.01, 0.0)
        end do
      else
        do j = 1, n
          do i = max(1, j - kd), j
            if (i == j) then
              call slarnv(1, iseed, 1, rval1)
              ab_dir_full(idir, kd + 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, 0.0)
            else
              call slarnv(1, iseed, 1, rval1)
              call slarnv(1, iseed, 1, rval2)
              ab_dir_full(idir, kd + 1 + i - j, j) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
            end if
          end do
        end do
        do i = 1, n
          call slarnv(1, iseed, 1, rval1)
          bb_dir_full(idir, kd + 1, i) = cmplx((rval1(1) * 2.0 - 1.0) * 0.01, 0.0)
        end do
      end if
    end do

    zd = (0.0e0, 0.0e0)
    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do

    max_rel_err = 0.0e0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0 - 1.0
        end do
      else
        do i = 1, n
          call slarnv(1, iseed, 1, rval1)
          wd(i) = rval1(1) * 2.0 - 1.0
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      ab = ab_orig
      bb = bb_orig
      abd = (0.0e0, 0.0e0)
      bbd = (0.0e0, 0.0e0)
      z = (0.0e0, 0.0e0)
      work = (0.0e0, 0.0e0)
      workd = (0.0e0, 0.0e0)
      call chbgv_bv(jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                    w, wd_mv, z, zd_mv, ldz, work, workd, lwork, rwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0e0
        if (uplo == 'L') then
          do j = 1, n
            do i = j, min(n, j + kd)
              vjp_ad = vjp_ad + REAL(conjg(ab_dir_full(idir, 1 + i - j, j)) * abd(idir, 1 + i - j, j)) + &
                       REAL(conjg(bb_dir_full(idir, 1 + i - j, j)) * bbd(idir, 1 + i - j, j))
            end do
          end do
        else
          do j = 1, n
            do i = max(1, j - kd), j
              vjp_ad = vjp_ad + REAL(conjg(ab_dir_full(idir, kd + 1 + i - j, j)) * abd(idir, kd + 1 + i - j, j)) + &
                       REAL(conjg(bb_dir_full(idir, kd + 1 + i - j, j)) * bbd(idir, kd + 1 + i - j, j))
            end do
          end do
        end if

        ab_plus = ab_orig + h * ab_dir_full(idir, :, :)
        ab_minus = ab_orig - h * ab_dir_full(idir, :, :)
        bb_plus = bb_orig + h * bb_dir_full(idir, :, :)
        bb_minus = bb_orig - h * bb_dir_full(idir, :, :)

        if (uplo == 'L') then
          do i = 1, n
            if (real(bb_plus(1, i)) <= 0.1) bb_plus(1, i) = cmplx(0.1, 0.0)
            if (real(bb_minus(1, i)) <= 0.1) bb_minus(1, i) = cmplx(0.1, 0.0)
          end do
        else
          do i = 1, n
            if (real(bb_plus(kd + 1, i)) <= 0.1) bb_plus(kd + 1, i) = cmplx(0.1, 0.0)
            if (real(bb_minus(kd + 1, i)) <= 0.1) bb_minus(kd + 1, i) = cmplx(0.1, 0.0)
          end do
        end if

        work = (0.0e0, 0.0e0)
        rwork = 0.0e0
        z_fd = (0.0e0, 0.0e0)
        call chbgv(jobz, uplo, n, ka, kb, ab_plus, ldab, bb_plus, ldbb, w_plus, z_fd, ldz, work, rwork, info)
        if (info /= 0) cycle
        work = (0.0e0, 0.0e0)
        rwork = 0.0e0
        z_fd = (0.0e0, 0.0e0)
        call chbgv(jobz, uplo, n, ka, kb, ab_minus, ldab, bb_minus, ldbb, w_minus, z_fd, ldz, work, rwork, info)
        if (info /= 0) cycle
        call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
        call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

        vjp_fd = 0.0e0
        do i = 1, n
          dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0e0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do

        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
        rel_err = abs_error / abs_reference
        if (rel_err /= rel_err) cycle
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
    write (*, *) ''

    end if

    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write (*, *) 'PASS (CHBGV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (CHBGV reverse_vector)'
  end if
  deallocate (work, workd, rwork, z_fd)

contains
  subroutine reorder_by_closest(n_in, w_ref_in, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref_in(n_in), w_target(n_in)
    real, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: i_loc, j_loc, best_j
    real :: best_diff, diff

    used = .false.
    do i_loc = 1, n_in
      best_diff = 1.0e30
      best_j = i_loc
      do j_loc = 1, n_in
        if (.not. used(j_loc)) then
          diff = abs(w_ref_in(i_loc) - w_target(j_loc))
          if (diff < best_diff) then
            best_diff = diff
            best_j = j_loc
          end if
        end if
      end do
      w_reord(i_loc) = w_target(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest

end program test_chbgv_bv
