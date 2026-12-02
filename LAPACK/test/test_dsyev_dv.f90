! Test program for DSYEV vector forward mode (DSYEV_DV)
! Validates by comparing DSYEV_DV output to central finite differences.
! UPLO loop and eigenvalue-gap precheck align with test_dsyev.f90 / reverse drivers.
program test_dsyev_dv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none
  external :: dsyev, dsyev_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ndir = 2
  double precision, parameter :: h = 1.0d-6

  character :: jobz, uplo
  character :: jobz_values(2)
  character :: uplo_values(2)
  integer :: uplo_idx, jobz_idx
  integer :: info, m, idir, i, j, iseed(4), lwork
  double precision :: a(lda, n), w(n), ad(ndir, lda, n), wd(ndir, n)
  double precision :: ad_orig(ndir, lda, n)
  double precision :: z_orig(lda, n)
  double precision, allocatable :: work(:), workd(:, :)
  double precision :: a_orig(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: w_fwd(n), w_bwd(n)
  double precision, allocatable :: work_fd(:)
  integer :: info_fd
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  double precision :: dot_val, sign_correction
  logical :: has_large_errors
  double precision :: max_err_w_all, max_err_z_all

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  lwork = -1
  allocate(work(1))
  call dsyev(jobz, 'L', n, a, lda, w, work, lwork, info)
  lwork = max(1, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd(ndir, lwork))
  allocate(work_fd(lwork))

  max_err_w_all = 0.0d0
  max_err_z_all = 0.0d0

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DSYEV_DV (vector forward mode)'
  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a,i0)') 'Matrix size (n): ', n
  write (*, '(1x,a,i0)') 'Directions (ndir): ', ndir
  write (*, '(1x,a)') ''

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '----------------------------------------'
    write (*, '(1x,a,a1,a,a1)') 'JOBZ = ', jobz, '  UPLO = ', uplo
    write (*, '(1x,a)') '----------------------------------------'

    iseed = (/808, 4071, 3478, 3191/)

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

    ad = 0.0d0
    if (uplo == 'L') then
      do idir = 1, ndir
        do j = 1, n
          do i = j, n
            call dlarnv(1, iseed, 1, ad(idir, i, j))
            ad(idir, i, j) = ad(idir, i, j) * 2.0d0 - 1.0d0
          end do
        end do
      end do
    else
      do idir = 1, ndir
        do j = 1, n
          do i = 1, j
            call dlarnv(1, iseed, 1, ad(idir, i, j))
            ad(idir, i, j) = ad(idir, i, j) * 2.0d0 - 1.0d0
          end do
        end do
      end do
    end if

    a_orig = a
    ! Tangent directions for FD — must be saved: DSYEV_DV overwrites AD with dZ.
    ad_orig = ad

    a = a_orig
    call dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DSYEV returned info = ', info
      stop 1
    end if
    if (jobz == 'V') then
      z_orig = a
    end if

    if (has_tiny_eigengap_real_dp(w, n)) then
      write (*, *) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    a = a_orig
    call dsyev_dv(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, info, ndir)
    if (jobz == 'N') then
      if (info /= -1) then
        write (*, *) 'FAIL: expected DSYEV_DV info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if
    if (info /= 0) then
      write (*, *) 'FAIL: DSYEV_DV returned info = ', info
      stop 1
    end if

    m = n
    write (*, '(1x,a)') 'DSYEV_DV completed successfully'
    write (*, '(1x,a)') 'Checking derivatives vs central finite differences...'
    write (*, '(1x,a,es15.8)') 'Step size h = ', h
    write (*, '(1x,a)') ''

    do idir = 1, ndir
      has_large_errors = .false.
      max_err_w = 0.0d0
      max_err_z = 0.0d0

      a_plus = a_orig
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            a_plus(i, j) = a_plus(i, j) + h * ad_orig(idir, i, j)
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            a_plus(i, j) = a_plus(i, j) + h * ad_orig(idir, i, j)
          end do
        end do
      end if
      call dsyev(jobz, uplo, n, a_plus, lda, w_fwd, work_fd, lwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
        stop 1
      end if

      a_minus = a_orig
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            a_minus(i, j) = a_minus(i, j) - h * ad_orig(idir, i, j)
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            a_minus(i, j) = a_minus(i, j) - h * ad_orig(idir, i, j)
          end do
        end do
      end if
      call dsyev(jobz, uplo, n, a_minus, lda, w_bwd, work_fd, lwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
        stop 1
      end if

      ! Align eigenvector columns with reference z_orig (same as test_dsyev.f90)
      do j = 1, m
        dot_val = 0.0d0
        do i = 1, n
          dot_val = dot_val + a_plus(i, j) * z_orig(i, j)
        end do
        if (dot_val < 0.0d0) a_plus(1:n, j) = -a_plus(1:n, j)
        dot_val = 0.0d0
        do i = 1, n
          dot_val = dot_val + a_minus(i, j) * z_orig(i, j)
        end do
        if (dot_val < 0.0d0) a_minus(1:n, j) = -a_minus(1:n, j)
      end do

      do i = 1, m
        central_diff = (w_fwd(i) - w_bwd(i)) / (2.0d0 * h)
        ad_result = wd(idir, i)
        ! Same relative error as test_dsyev.f90 check_derivatives_numerically
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_err_w = max(max_err_w, rel_err)
        if (rel_err > 1.0d-4) has_large_errors = .true.
      end do

      ! Z derivatives: sign_correction vs AD (test_dsyev.f90 check_derivatives_numerically)
      do j = 1, m
        dot_val = 0.0d0
        do i = 1, n
          dot_val = dot_val + ad(idir, i, j) * ad(idir, i, j)
        end do
        if (dot_val < 1.0d-6 * 1.0d-6 * n) then
          sign_correction = 1.0d0
        else
          dot_val = 0.0d0
          do i = 1, n
            dot_val = dot_val + &
              ((a_plus(i, j) - a_minus(i, j)) / (2.0d0 * h)) * ad(idir, i, j)
          end do
          if (dot_val < 0.0d0) then
            sign_correction = -1.0d0
          else
            sign_correction = 1.0d0
          end if
        end if
        do i = 1, n
          central_diff = sign_correction * (a_plus(i, j) - a_minus(i, j)) / (2.0d0 * h)
          ad_result = ad(idir, i, j)
          if (abs(ad_result) < 1.0d-6) cycle
          rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-4) has_large_errors = .true.
        end do
      end do

      max_err_w_all = max(max_err_w_all, max_err_w)
      max_err_z_all = max(max_err_z_all, max_err_z)

      if (has_large_errors) then
        write (*, *) 'FAIL: Large errors detected in derivatives'
        stop 1
      end if
    end do
    end do
  end do

  write (*, *) 'Maximum relative error (W):', max_err_w_all
  write (*, *) 'Maximum relative error (Z):', max_err_z_all
  if (max(max_err_w_all, max_err_z_all) < 1.0d-6) then
    write (*, *) 'PASS: Derivatives are accurate to machine precision'
  else if (max(max_err_w_all, max_err_z_all) < 1.0d-4) then
    write (*, *) 'PASS: Derivatives are reasonably accurate'
  else
    write (*, *) 'WARNING: Derivatives may have significant errors'
  end if
  write (*, '(1x,a)') 'Test completed successfully'
  write (*, '(1x,a)') '========================================'
  deallocate (work, workd, work_fd)
end program test_dsyev_dv
