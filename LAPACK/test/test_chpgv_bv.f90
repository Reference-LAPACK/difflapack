! CHPGV reverse_vector: eigenvalue-only VJP vs FD (zd=0); strict suite; legacy RNG flush before dirs; no STOP.
program test_chpgv_bv
  use test_precheck_common, only: has_tiny_eigengap_real_sp, make_well_separated_packed_cp
  implicit none

  external :: chpgv, chpgv_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: itype = 1
  integer, parameter :: n_trials = 3

  integer :: info, uplo_idx, idir, it, n_checked, m
  character(len=1) :: jobz, uplo
  logical :: suite_all, uplo_pass

  complex :: ap(np), bp(np)
  complex :: apbar(ndir, np), bpbar(ndir, np)
  real :: w(n), w_b(n), wd(n), wd_mv(ndir, n)
  complex :: z(ldz, n), z_b(ldz, n)

  integer :: lwork, lrwork
  complex, allocatable :: work(:), workd(:, :)
  real, allocatable :: rwork(:)

  complex :: ap_orig(np), bp_orig(np)
  complex :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  complex :: ap_dir_full(ndir, np), bp_dir_full(ndir, np)
  real :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)
  complex :: zd(ldz, n)
  complex :: zd_mv(ndir, ldz, n)

  integer :: i, j, k
  integer :: iseed(4)
  real :: rval1(1), rval2(1)
  real, parameter :: h = 1.0e-3
  real :: vjp_ad, vjp_fd, dw, abs_error, abs_reference, rel_err, max_rel_err
  real, parameter :: fail_tol = 4.0e-1

  jobz = 'V'
  m = n

  lwork = 10 * max(1, 2 * n - 1)
  lrwork = 10 * max(1, 3 * n - 2)
  allocate(work(lwork), workd(ndir, lwork), rwork(lrwork))

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing CHPGV reverse_vector UPLO=', uplo
    write (*, *) 'ndir=', ndir
    write (*, *) '========================================'

    iseed = (/2304, MOD(1939+(42 + uplo_idx)*7, 4096), MOD(3717+(42 + uplo_idx)*13, 4096), 2*MOD(1240+(42 + uplo_idx)*19, 2048)+1/)

    k = 1
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ap_orig(k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.5, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bp_orig(k) = cmplx(3.0 + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ap_orig(k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            bp_orig(k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.05, (rval2(1) * 2.0 - 1.0) * 0.05)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ap_orig(k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.5, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bp_orig(k) = cmplx(3.0 + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ap_orig(k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.2, (rval2(1) * 2.0 - 1.0) * 0.2)
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            bp_orig(k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.05, (rval2(1) * 2.0 - 1.0) * 0.05)
          end if
          k = k + 1
        end do
      end do
    end if
    call make_well_separated_packed_cp(ap_orig, n, uplo)

    ap = ap_orig
    bp = bp_orig
    work = (0.0, 0.0)
    rwork = 0.0
    call chpgv(itype, jobz, uplo, n, ap, bp, w_ref, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': CHPGV primal INFO=', info
    else if (has_tiny_eigengap_real_sp(w_ref, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    zd = (0.0, 0.0)

    ! Legacy driver drew wd before building directions; consume RNG in the same order
    ! so packed tangents match the reference implementation.
    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
    end do

    ap_dir_full = (0.0, 0.0)
    bp_dir_full = (0.0, 0.0)
    do idir = 1, ndir
      k = 1
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            if (i == j) then
              call slarnv(1, iseed, 1, rval1)
              ap_dir_full(idir, k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, 0.0)
              call slarnv(1, iseed, 1, rval1)
              bp_dir_full(idir, k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02, 0.0)
            else
              call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
              ap_dir_full(idir, k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
              bp_dir_full(idir, k) = (0.0, 0.0)
            end if
            k = k + 1
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            if (i == j) then
              call slarnv(1, iseed, 1, rval1)
              ap_dir_full(idir, k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, 0.0)
              call slarnv(1, iseed, 1, rval1)
              bp_dir_full(idir, k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.02, 0.0)
            else
              call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
              ap_dir_full(idir, k) = cmplx((rval1(1) * 2.0 - 1.0) * 0.1, (rval2(1) * 2.0 - 1.0) * 0.1)
              bp_dir_full(idir, k) = (0.0, 0.0)
            end if
            k = k + 1
          end do
        end do
      end if
    end do

    do i = 1, n
      call slarnv(1, iseed, 1, wd(i))
    end do

    max_rel_err = 0.0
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

      ap = ap_orig
      bp = bp_orig
      work = (0.0, 0.0)
      workd = (0.0, 0.0)
      rwork = 0.0
      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do
      call chpgv_bv(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w_b, wd_mv, z_b, zd_mv, ldz, work, workd, lwork, rwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0
        do k = 1, np
          vjp_ad = vjp_ad + real(conjg(ap_dir_full(idir, k)) * apbar(idir, k)) &
            & + real(conjg(bp_dir_full(idir, k)) * bpbar(idir, k))
        end do

        ap_plus = ap_orig + h * ap_dir_full(idir, :)
        ap_minus = ap_orig - h * ap_dir_full(idir, :)
        bp_plus = bp_orig + h * bp_dir_full(idir, :)
        bp_minus = bp_orig - h * bp_dir_full(idir, :)

        k = 1
        if (uplo == 'L') then
          do j = 1, n
            do i = j, n
              if (i == j) then
                if (real(bp_plus(k)) <= 1.0e-4) bp_plus(k) = cmplx(1.0e-4, 0.0)
                if (real(bp_minus(k)) <= 1.0e-4) bp_minus(k) = cmplx(1.0e-4, 0.0)
              end if
              k = k + 1
            end do
          end do
        else
          do j = 1, n
            do i = 1, j
              if (i == j) then
                if (real(bp_plus(k)) <= 1.0e-4) bp_plus(k) = cmplx(1.0e-4, 0.0)
                if (real(bp_minus(k)) <= 1.0e-4) bp_minus(k) = cmplx(1.0e-4, 0.0)
              end if
              k = k + 1
            end do
          end do
        end if

        work = (0.0, 0.0)
        rwork = 0.0
        call chpgv(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z, ldz, work, rwork, info)
        if (info /= 0) cycle

        work = (0.0, 0.0)
        rwork = 0.0
        call chpgv(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z, ldz, work, rwork, info)
        if (info /= 0) cycle

        call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
        call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

        vjp_fd = 0.0
        do i = 1, n
          dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do

        if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) cycle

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

  deallocate(work, workd, rwork)
  if (suite_all) then
    write (*, *) 'PASS (CHPGV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (CHPGV reverse_vector)'
  end if

contains

  subroutine reorder_by_closest(n_in, w_ref, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref(n_in), w_target(n_in)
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
          diff = abs(w_ref(ii) - w_target(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      w_reord(ii) = w_target(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest
end program test_chpgv_bv
