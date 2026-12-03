! DSYEVX reverse_vector: one DSYEVX_BV per trial; strict (n_trials, n_checked, RNG sync); no STOP.
program test_dsyevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsyevx, dsyevx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: jobz_idx, range_idx, uplo_idx
  integer :: info, m, lwork
  integer :: il, iu
  integer :: idir, it, n_checked
  double precision :: vl, vu, abstol

  double precision :: a(lda, n), w(n), w_b(n), z(ldz, n), z_b(ldz, n)
  double precision, allocatable :: work(:)
  double precision, allocatable :: workd_bv(:, :)
  integer :: iwork(5 * n)
  integer :: ifail(n)

  double precision :: wd(n), zd(ldz, n)
  double precision :: ad(lda, n)
  double precision :: ad_bv(ndir, lda, n)
  double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n)

  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  double precision :: z_plus(ldz, n), z_minus(ldz, n)

  double precision :: a_orig(lda, n), a_dir(lda, n)
  double precision :: a_dir_full(ndir, lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)

  double precision :: h
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz
  double precision :: dot_product_val
  double precision :: abs_error, abs_reference, relative_error
  double precision :: max_rel_err
  double precision, parameter :: fail_tol = 1.0d-4
  logical :: fd_ok, suite_all, uplo_pass, bv_ok

  integer :: i, j
  integer :: iseed(4)

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'

  jobz = 'V'
  range = 'A'
  abstol = 0.0d0
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(8 * n, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd_bv(ndir, lwork))

  h = 1.0d-6

  suite_all = .true.
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0d0
        vu = 0.0d0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0d0
        vu = 0.0d0
        il = 1
        iu = n
      else
        vl = -1.0d6
        vu = 1.0d6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)
        uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing DSYEVX reverse_vector JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/2977, MOD(1067+(42 + uplo_idx)*7, 4096), MOD(2326+(42 + uplo_idx)*13, 4096), 2*MOD(1026+(42 + uplo_idx)*19, 2048)+1/)

    a = 0.0d0
    do i = 1, n
      a(i, i) = dble(i)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0d0 - 1.0d0) * 0.1d0
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0d0 - 1.0d0) * 0.1d0
        end do
      end do
    end if

    a_orig = a

    a = a_orig
    call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSYEVX primal info = ', info
    else if (m /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSYEVX primal m/=n', m
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    if (jobz == 'N') then
      a = a_orig
      wd_mv = 0.0d0
      zd_mv = 0.0d0
      call dsyevx_bv(jobz, range, uplo, n, a, ad_bv, lda, vl, vu, il, iu, abstol, m, &
           w_b, wd_mv, z_b, zd_mv, ldz, work, workd_bv, lwork, iwork, ifail, info, ndir)
      if (info /= -1) then
        write (*, *) 'FAIL: expected DSYEVX_BV info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      uplo_pass = .true.
      write (*, *) 'PASS (expected reject): JOBZ=N'
      write (*, *) ''
    else

    write (*, *) 'Number of eigenvalues found: ', m
    write (*, *) ''

    ! Legacy drew wd and zd before directions; consume RNG in the same order.
    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, zd(i, j))
      end do
    end do

    a_dir_full = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        if (uplo == 'L') then
          do i = j, n
            call dlarnv(1, iseed, 1, a_dir_full(idir, i, j))
            a_dir_full(idir, i, j) = (a_dir_full(idir, i, j) * 2.0d0 - 1.0d0) * 0.2d0
          end do
        else
          do i = 1, j
            call dlarnv(1, iseed, 1, a_dir_full(idir, i, j))
            a_dir_full(idir, i, j) = (a_dir_full(idir, i, j) * 2.0d0 - 1.0d0) * 0.2d0
          end do
        end if
      end do
    end do

    max_rel_err = 0.0d0
    n_checked = 0
    workd_bv = 0.0d0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
          end do
        end do
      else
        do i = 1, n
          call dlarnv(1, iseed, 1, wd(i))
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            call dlarnv(1, iseed, 1, zd(i, j))
            zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      a = a_orig
      call dsyevx_bv(jobz, range, uplo, n, a, ad_bv, lda, vl, vu, il, iu, abstol, m, &
           w_b, wd_mv, z_b, zd_mv, ldz, work, workd_bv, lwork, iwork, ifail, info, ndir)
      bv_ok = (info == 0)
      if (.not. bv_ok) cycle

      do idir = 1, ndir
        a_dir(:, :) = a_dir_full(idir, :, :)
        ad(:, :) = ad_bv(idir, :, :)

        call check_vjp_against_finite_differences(fd_ok, relative_error)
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
    write (*, *) ''

    end if
    end if

    if (.not. uplo_pass) suite_all = .false.
      end do
    end do
  end do

  if (suite_all) then
    write (*, *) 'PASS (DSYEVX reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSYEVX reverse_vector)'
  end if

  deallocate(work, workd_bv)

contains

  subroutine check_vjp_against_finite_differences(ok, rel_out)
    implicit none
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out
    integer :: ii, jj

    ok = .false.
    rel_out = 0.0d0

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + a_dir(ii, jj) * ad(ii, jj)
        end do
      end do
    end if

    a_plus = 0.0d0
    a_minus = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_plus(ii, jj) = a_orig(ii, jj) + h * a_dir(ii, jj)
          a_minus(ii, jj) = a_orig(ii, jj) - h * a_dir(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_plus(ii, jj) = a_orig(ii, jj) + h * a_dir(ii, jj)
          a_minus(ii, jj) = a_orig(ii, jj) - h * a_dir(ii, jj)
        end do
      end do
    end if

    a = a_plus
    call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_plus, z_plus, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) return

    a = a_minus
    call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) return

    do jj = 1, m
      dot_product_val = 0.0d0
      do ii = 1, n
        dot_product_val = dot_product_val + z_plus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0d0) then
        do ii = 1, n
          z_plus(ii, jj) = -z_plus(ii, jj)
        end do
      end if

      dot_product_val = 0.0d0
      do ii = 1, n
        dot_product_val = dot_product_val + z_minus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0d0) then
        do ii = 1, n
          z_minus(ii, jj) = -z_minus(ii, jj)
        end do
      end if
    end do

    vjp_fd = 0.0d0
    do ii = 1, m
      dw = (w_plus(ii) - w_minus(ii)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do

    do jj = 1, m
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(ii, jj) * dz
      end do
    end do

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    rel_out = relative_error
    ok = .true.

  end subroutine check_vjp_against_finite_differences

end program test_dsyevx_bv
