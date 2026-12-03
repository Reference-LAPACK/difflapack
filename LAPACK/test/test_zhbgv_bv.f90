! ZHBGV reverse_vector: generalized Hermitian band; eigenvalue-only; strict suite; no STOP.
program test_zhbgv_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_banded_zp
  implicit none

  external :: zhbgv, zhbgv_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, uplo
  integer :: info
  integer :: ka, kb

  double precision :: vl, vu, abstol
  integer :: i, j, uplo_idx, idir, it, n_checked, iseed(4)
  logical :: suite_all, uplo_pass
  double precision :: rval1(1), rval2(1)
  double precision, parameter :: h = 1.0d-5

  complex*16 :: ab(ldab, n), bb(ldbb, n)
  complex*16 :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  complex*16 :: z(ldz, n), zd(ldz, n), zd_mv(ndir, ldz, n)

  double precision :: w(n), wd(n), wd_mv(ndir, n)

  integer :: lwork, lrwork
  complex*16, allocatable :: work(:), workd(:, :)
  double precision, allocatable :: rwork(:)

  complex*16, allocatable :: z_fd(:, :)
  complex*16 :: ab_orig(ldab, n), bb_orig(ldbb, n)
  complex*16 :: ab_dir_full(ndir, ldab, n), bb_dir_full(ndir, ldbb, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  double precision :: w_plus(n), w_minus(n)
  double precision :: w_ref(n), w_plus_reord(n), w_minus_reord(n)

  double precision :: vjp_ad, vjp_fd, dw
  double precision :: abs_error, abs_reference, rel_err, max_rel_err
  double precision, parameter :: fail_tol = 5.0d-3

  jobz = 'V'
  uplo = 'L'
  ka = kd
  kb = kd

  vl = 0.0d0
  vu = 0.0d0
  abstol = 0.0d0

  lwork = 8 * n
  lrwork = 8 * n
  allocate (work(lwork), workd(ndir, lwork), rwork(lrwork))
  allocate (z_fd(n, n))

  work = (0.0d0, 0.0d0)
  workd = (0.0d0, 0.0d0)
  rwork = 0.0d0
  zd = (0.0d0, 0.0d0)

  suite_all = .true.
  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    uplo_pass = .false.

    iseed = (/2172, MOD(2547+(42 + uplo_idx)*7, 4096), MOD(1131+(42 + uplo_idx)*13, 4096), 2*MOD(1845+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    bb_orig = (0.0d0, 0.0d0)

    ! Initialize A (Hermitian banded) and B (HPD Hermitian banded).
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ab_orig(1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bb_orig(1 + i - j, j) = dcmplx(4.0d0 + dble(i) + abs(rval1(1)), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            ab_orig(1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            bb_orig(1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.02d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.02d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j - kd), j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ab_orig(kd + 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bb_orig(kd + 1 + i - j, j) = dcmplx(4.0d0 + dble(j) + abs(rval1(1)), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            ab_orig(kd + 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            bb_orig(kd + 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.02d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.02d0)
          end if
        end do
        call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
      end do
    end if

    ab = ab_orig
    bb = bb_orig
    work = (0.0d0, 0.0d0)
    rwork = 0.0d0
    z = (0.0d0, 0.0d0)
    call zhbgv(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w_ref, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHBGV primal info = ', info
    else if (has_tiny_eigengap_real_dp(w_ref, n)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    ! Direction tangents (eigenvalue-only => ZD=0).
    ab_dir_full = (0.0d0, 0.0d0)
    bb_dir_full = (0.0d0, 0.0d0)
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j, min(n, j + kd)
            if (i == j) then
              call dlarnv(1, iseed, 1, rval1)
              ab_dir_full(idir, 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, 0.0d0)
            else
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              ab_dir_full(idir, 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
            end if
          end do
        end do
        ! Keep B direction diagonal-only for HPD stability.
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1)
          bb_dir_full(idir, 1, i) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.01d0, 0.0d0)
        end do
      else
        do j = 1, n
          do i = max(1, j - kd), j
            if (i == j) then
              call dlarnv(1, iseed, 1, rval1)
              ab_dir_full(idir, kd + 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, 0.0d0)
            else
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              ab_dir_full(idir, kd + 1 + i - j, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
            end if
          end do
        end do
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1)
          bb_dir_full(idir, kd + 1, i) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.01d0, 0.0d0)
        end do
      end if
    end do

    zd = (0.0d0, 0.0d0)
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
          call dlarnv(1, iseed, 1, rval1)
          wd(i) = rval1(1) * 2.0d0 - 1.0d0
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      ab = ab_orig
      bb = bb_orig
      abd = (0.0d0, 0.0d0)
      bbd = (0.0d0, 0.0d0)
      z = (0.0d0, 0.0d0)
      work = (0.0d0, 0.0d0)
      workd = (0.0d0, 0.0d0)
      call zhbgv_bv(jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                    w, wd_mv, z, zd_mv, ldz, work, workd, lwork, rwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0d0
        if (uplo == 'L') then
          do j = 1, n
            do i = j, min(n, j + kd)
              vjp_ad = vjp_ad + DBLE(conjg(ab_dir_full(idir, 1 + i - j, j)) * abd(idir, 1 + i - j, j)) + &
                       DBLE(conjg(bb_dir_full(idir, 1 + i - j, j)) * bbd(idir, 1 + i - j, j))
            end do
          end do
        else
          do j = 1, n
            do i = max(1, j - kd), j
              vjp_ad = vjp_ad + DBLE(conjg(ab_dir_full(idir, kd + 1 + i - j, j)) * abd(idir, kd + 1 + i - j, j)) + &
                       DBLE(conjg(bb_dir_full(idir, kd + 1 + i - j, j)) * bbd(idir, kd + 1 + i - j, j))
            end do
          end do
        end if

        ab_plus = ab_orig + h * ab_dir_full(idir, :, :)
        ab_minus = ab_orig - h * ab_dir_full(idir, :, :)
        bb_plus = bb_orig + h * bb_dir_full(idir, :, :)
        bb_minus = bb_orig - h * bb_dir_full(idir, :, :)

        ! Keep B diagonal positive-ish.
        if (uplo == 'L') then
          do i = 1, n
            if (dble(bb_plus(1, i)) <= 0.1d0) bb_plus(1, i) = dcmplx(0.1d0, 0.0d0)
            if (dble(bb_minus(1, i)) <= 0.1d0) bb_minus(1, i) = dcmplx(0.1d0, 0.0d0)
          end do
        else
          do i = 1, n
            if (dble(bb_plus(kd + 1, i)) <= 0.1d0) bb_plus(kd + 1, i) = dcmplx(0.1d0, 0.0d0)
            if (dble(bb_minus(kd + 1, i)) <= 0.1d0) bb_minus(kd + 1, i) = dcmplx(0.1d0, 0.0d0)
          end do
        end if

        work = (0.0d0, 0.0d0)
        rwork = 0.0d0
        z_fd = (0.0d0, 0.0d0)
        call zhbgv(jobz, uplo, n, ka, kb, ab_plus, ldab, bb_plus, ldbb, w_plus, z_fd, ldz, work, rwork, info)
        if (info /= 0) cycle
        work = (0.0d0, 0.0d0)
        rwork = 0.0d0
        z_fd = (0.0d0, 0.0d0)
        call zhbgv(jobz, uplo, n, ka, kb, ab_minus, ldab, bb_minus, ldbb, w_minus, z_fd, ldz, work, rwork, info)
        if (info /= 0) cycle
        call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
        call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

        vjp_fd = 0.0d0
        do i = 1, n
          dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0d0 * h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do

        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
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
    write (*, *) 'PASS (ZHBGV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (ZHBGV reverse_vector)'
  end if
  deallocate (work, workd, rwork, z_fd)

contains
  subroutine reorder_by_closest(n_in, w_ref_in, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref_in(n_in), w_target(n_in)
    double precision, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: i_loc, j_loc, best_j
    double precision :: best_diff, diff

    used = .false.
    do i_loc = 1, n_in
      best_diff = 1.0d30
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

end program test_zhbgv_bv

