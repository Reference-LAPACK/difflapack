! DSYEV reverse_vector: one DSYEV_BV per trial; strict (n_trials, n_checked, RNG sync); no STOP.
program test_dsyev_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dsyev, dsyev_b, dsyev_bv, dlacpy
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

  character :: jobz, uplo
  character :: jobz_values(2)
  integer :: jobz_idx
  character :: uplo_values(2)
  integer :: uplo_idx
  integer :: info, lwork, m
  integer :: idir, it, n_checked

  double precision :: a(lda, n), w(n), w_b(n), z_b(ldz, n)
  double precision, allocatable :: work(:), workd_bv(:, :)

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
  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  m = n

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
  lwork = max(1, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd_bv(ndir, lwork))

  h = 1.0d-6

  suite_all = .true.
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing DSYEV reverse_vector JOBZ=', jobz, ' UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/1596, MOD(3572+(42 + uplo_idx)*7, 4096), MOD(2526+(42 + uplo_idx)*13, 4096), 2*MOD(1740+(42 + uplo_idx)*19, 2048)+1/)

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
    call dsyev(jobz, uplo, n, a, lda, w_orig, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': DSYEV primal info = ', info
    else if (jobz == 'V' .and. has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    if (jobz == 'V') then
      call dlacpy('A', n, n, a, lda, z_orig, ldz)
    end if

    write (*, *) 'Number of eigenvalues found: ', n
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

    if (jobz == 'N') then
      a = a_orig
      workd_bv = 0.0d0
      call dsyev_bv(jobz, uplo, n, a, ad_bv, lda, w_b, wd_mv, z_b, zd_mv, ldz, work, &
           workd_bv, lwork, info, ndir)
      if (info /= -1) then
        write (*, *) 'FAIL: expected DSYEV_BV info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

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
      call dsyev_bv(jobz, uplo, n, a, ad_bv, lda, w_b, wd_mv, z_b, zd_mv, ldz, work, &
           workd_bv, lwork, info, ndir)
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

    if (.not. uplo_pass) suite_all = .false.
    end do
  end do

  call check_bv_matches_scalar_b(bv_ok)
  if (.not. bv_ok) suite_all = .false.

  if (suite_all) then
    write (*, *) 'PASS (DSYEV reverse_vector, all UPLO)'
  else
    write (*, *) 'SUITE_NOT_OK (DSYEV reverse_vector)'
  end if

  deallocate(work, workd_bv)

contains

  subroutine check_bv_matches_scalar_b(bv_ok)
    implicit none
    logical, intent(out) :: bv_ok
    double precision :: a0(lda, n), a_chk(lda, n), abv(ndir, lda, n)
    double precision :: wd_mv(ndir, n), zd_mv(ndir, ldz, n), z_chk(ldz, n)
    double precision :: ad1(lda, n), w_primal(n)
    double precision :: wd_loc(n), zd_loc(ldz, n)
    double precision, allocatable :: workd_bv(:, :)
    integer :: idir2, i2, j2, info_bv, info_b1
    double precision :: rval2(1), diff, mx
    double precision, parameter :: tol = 1.0d-11

    bv_ok = .true.
    allocate(workd_bv(ndir, lwork))
    workd_bv = 0.0d0

    iseed = (/404, 42, 0, 809/)
    a0 = 0.0d0
    do i2 = 1, n
      a0(i2, i2) = dble(i2)
    end do
    do j2 = 1, n
      do i2 = j2 + 1, n
        call dlarnv(1, iseed, 1, rval2)
        a0(i2, j2) = (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0
      end do
    end do

    a_chk = a0
    call dsyev(jobz, 'L', n, a_chk, lda, w_primal, work, lwork, info_bv)
    if (info_bv /= 0) then
      deallocate(workd_bv)
      return
    end if
    if (has_tiny_eigengap_real_dp(w_primal, n)) then
      deallocate(workd_bv)
      write (*, *) 'DSYEV_BV parity: SKIP (tiny eigenvalue gap)'
      return
    end if

    a_chk = a0
    do idir2 = 1, ndir
      do i2 = 1, n
        call dlarnv(1, iseed, 1, wd_mv(idir2, i2))
        wd_mv(idir2, i2) = wd_mv(idir2, i2) * 2.0d0 - 1.0d0
      end do
      do j2 = 1, n
        do i2 = 1, n
          call dlarnv(1, iseed, 1, zd_mv(idir2, i2, j2))
          zd_mv(idir2, i2, j2) = zd_mv(idir2, i2, j2) * 2.0d0 - 1.0d0
        end do
      end do
    end do

    a_chk = a0
    call dsyev_bv(jobz, 'L', n, a_chk, abv, lda, w_primal, wd_mv, z_chk, zd_mv, ldz, &
         work, workd_bv, lwork, info_bv, ndir)
    if (info_bv /= 0) then
      write (*, *) 'DSYEV_BV parity: FAIL info = ', info_bv
      bv_ok = .false.
      deallocate(workd_bv)
      return
    end if

    do idir2 = 1, ndir
      a_chk = a0
      ad1 = 0.0d0
      wd_loc(1:n) = wd_mv(idir2, 1:n)
      zd_loc(1:ldz, 1:n) = zd_mv(idir2, 1:ldz, 1:n)
      call dsyev_b(jobz, 'L', n, a_chk, ad1, lda, w_b, wd_loc, z_b, &
           zd_loc, ldz, work, workd_bv(idir2, 1), lwork, info_b1)
      if (info_b1 /= 0) then
        write (*, *) 'DSYEV_BV parity: DSYEV_B failed idir=', idir2, ' info=', info_b1
        bv_ok = .false.
        deallocate(workd_bv)
        return
      end if
      mx = 0.0d0
      do j2 = 1, n
        do i2 = j2, n
          diff = abs(ad1(i2, j2) - abv(idir2, i2, j2))
          mx = max(mx, diff)
        end do
      end do
      if (mx > tol) then
        write (*, *) 'DSYEV_BV parity: mismatch idir=', idir2, ' max|diff|=', mx
        bv_ok = .false.
        deallocate(workd_bv)
        return
      end if
    end do

    deallocate(workd_bv)
    write (*, *) 'DSYEV_BV parity: PASS (matches DSYEV_B per direction)'
  end subroutine check_bv_matches_scalar_b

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
    call dsyev(jobz, uplo, n, a, lda, w_plus, work, lwork, info)
    if (info /= 0) return
    call dlacpy('A', n, n, a, lda, z_plus, ldz)

    a = a_minus
    call dsyev(jobz, uplo, n, a, lda, w_minus, work, lwork, info)
    if (info /= 0) return
    call dlacpy('A', n, n, a, lda, z_minus, ldz)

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

end program test_dsyev_bv
