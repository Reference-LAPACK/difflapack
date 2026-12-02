! ZHBEV reverse_vector: Hermitian band, eigenvalue+eigenvector, strict suite.
program test_zhbev_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: zhbev, zhbev_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: lwork = n
  integer, parameter :: lrwork = 3*n - 2
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, idir, it, n_checked, m, info

  complex*16 :: ab(ldab, n), z(ldz, n)
  double precision :: w(n), w_b(n)
  complex*16 :: z_b(ldz, n)
  complex*16 :: work(lwork), workd(ndir, lwork)
  double precision :: rwork(lrwork), rworkd(lrwork)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)
  double precision :: wd_mv(ndir, n)
  complex*16 :: zd_mv(ndir, ldz, n)
  complex*16 :: abd(ndir, ldab, n)

  complex*16 :: ab_orig(ldab, n)
  double precision :: w_orig(n)
  complex*16 :: z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: ab_dir_full(ndir, ldab, n), ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(lrwork)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd, dw
  double precision :: abs_error, abs_reference, relative_error, max_rel_err
  double precision, parameter :: fail_tol = 1.0d-3
  complex*16 :: dot_prod
  logical :: fd_ok, suite_all, uplo_pass

  integer :: i, j
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  m = n

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing ZHBEV reverse_vector with UPLO=', uplo
    write (*, *) '========================================'

    iseed = (/1917, MOD(961+(42 + uplo_idx)*7, 4096), MOD(2999+(42 + uplo_idx)*13, 4096), 2*MOD(109+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        ab_orig(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
      end do
      ab_orig(1, j) = dcmplx(dble(j) * 3.0d0, 0.0d0)
    end do

    ab_dir_full = (0.0d0, 0.0d0)
    do idir = 1, ndir
      do j = 1, n
        do i = 1, ldab
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          ab_dir_full(idir, i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
        end do
        ab_dir_full(idir, 1, j) = dcmplx(dble(ab_dir_full(idir, 1, j)), 0.0d0)
      end do
    end do

    ab = ab_orig
    call zhbev(jobz, uplo, n, kd, ab, ldab, w_orig, z_orig, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHBEV primal info = ', info
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0d0 - 1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
      end do
    end do

    max_rel_err = 0.0d0
    n_checked = 0
    do it = 1, n_trials
      if (it > 1) then
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1)
          wd(i) = rval1(1) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            zd(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      ab = ab_orig
      abd = (0.0d0, 0.0d0)
      work = (0.0d0, 0.0d0)
      workd = (0.0d0, 0.0d0)
      rwork = 0.0d0
      rworkd = 0.0d0
      call zhbev_bv(jobz, uplo, n, kd, ab, abd, ldab, w_b, wd_mv, z_b, zd_mv, ldz, &
                    work, workd, lwork, rwork, rworkd, lrwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        call check_one_direction(idir, fd_ok, relative_error)
        if (.not. fd_ok) cycle
        max_rel_err = max(max_rel_err, relative_error)
        write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', relative_error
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
    write (*, *) 'PASS (ZHBEV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (ZHBEV reverse_vector)'
  end if

contains

  subroutine check_one_direction(idir_in, ok, rel_out)
    integer, intent(in) :: idir_in
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out
    integer :: ii, jj

    ok = .false.
    rel_out = 0.0d0

    vjp_ad = 0.0d0
    do jj = 1, n
      do ii = 1, ldab
        vjp_ad = vjp_ad + dble(dconjg(ab_dir_full(idir_in, ii, jj)) * abd(idir_in, ii, jj))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir_full(idir_in, :, :)
    ab_minus = ab_orig - h * ab_dir_full(idir_in, :, :)

    call zhbev(jobz, uplo, n, kd, ab_plus, ldab, w_plus, z_plus, ldz, work_fd, rwork_fd, info)
    if (info /= 0) return
    call zhbev(jobz, uplo, n, kd, ab_minus, ldab, w_minus, z_minus, ldz, work_fd, rwork_fd, info)
    if (info /= 0) return

    do jj = 1, n
      dot_prod = (0.0d0, 0.0d0)
      do ii = 1, n
        dot_prod = dot_prod + dconjg(z_orig(ii, jj)) * z_plus(ii, jj)
      end do
      if (abs(dot_prod) > 1.0d-10) z_plus(:, jj) = z_plus(:, jj) * dconjg(dot_prod) / abs(dot_prod)
      dot_prod = (0.0d0, 0.0d0)
      do ii = 1, n
        dot_prod = dot_prod + dconjg(z_orig(ii, jj)) * z_minus(ii, jj)
      end do
      if (abs(dot_prod) > 1.0d-10) z_minus(:, jj) = z_minus(:, jj) * dconjg(dot_prod) / abs(dot_prod)
    end do

    vjp_fd = 0.0d0
    do ii = 1, n
      dw = (w_plus(ii) - w_minus(ii)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do
    do jj = 1, n
      do ii = 1, n
        vjp_fd = vjp_fd + dble(dconjg(zd(ii, jj)) * (z_plus(ii, jj) - z_minus(ii, jj))) / (2.0d0 * h)
      end do
    end do

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    rel_out = relative_error
    ok = .true.
  end subroutine check_one_direction

end program test_zhbev_bv
