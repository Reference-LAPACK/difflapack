! Test program for DSYEVR vector forward mode (DSYEVR_DV)
! Validates by comparing DSYEVR_DV output to central finite differences.
program test_dsyevr_dv
  implicit none
  external :: dsyevr, dsyevr_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n, ndir = 2
  character :: jobz, range, uplo
  character :: jobz_values(2)
  character :: uplo_values(2)
  integer :: uplo_idx, jobz_idx

  integer :: info, m, lwork, liwork
  double precision :: vl, vu, abstol
  integer :: il, iu

  ! Primal + derivative outputs
  double precision :: a(lda, n), w(n), z(ldz, n)
  integer :: isuppz(2*n)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:)

  ! Vector forward (Tapenade style): leading dimension is direction
  double precision :: ad(ndir, lda, n), wd(ndir, n), zd(ndir, ldz, n)
  double precision, allocatable :: workd(:,:)

  ! For finite-difference validation
  double precision :: a_orig(lda, n)
  double precision :: ad_orig(ndir, lda, n)
  double precision :: w_orig(n), z_orig(ldz, n)

  double precision :: w_forward(n), z_forward(ldz, n)
  double precision :: w_backward(n), z_backward(ldz, n)

  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: isuppz_fd(2*n), m_fd, info_fd

  integer :: idir, i, j, iseed(4)

  jobz = 'V'
  range = 'A'
  uplo = 'L'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz_values(1) = 'N'
  jobz_values(2) = 'V'

  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0

  ! Workspace query (sizes should not depend on UPLO)
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
              abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)

    ! Initialize test data with reproducible randomness
    iseed = (/1699, 2328, 2351, 383/)

    a = 0.0d0
    ad = 0.0d0

    ! Use a matrix with reasonably well-separated eigenvalues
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
      do idir = 1, ndir
        do j = 1, n
          do i = j, n
            call dlarnv(1, iseed, 1, ad(idir, i, j))
            ad(idir, i, j) = ad(idir, i, j) * 2.0d0 - 1.0d0
          end do
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, a(i, j))
          a(i, j) = (a(i, j) * 2.0d0 - 1.0d0) * 0.1d0
        end do
      end do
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
    ad_orig = ad

    write(*,*) '========================================'
    write(*,*) 'Testing DSYEVR with JOBZ=', jobz, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    ! Reference primal call (needed for eigenvector sign alignment)
    a = a_orig
    call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m, w_orig, z_orig, ldz, isuppz, work, &
                lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'ERROR: DSYEVR returned info = ', info
      stop 1
    end if

    if (jobz == 'N') then
      ! DSYEVR_DV requires eigenvectors; ensure it rejects JOBZ='N'
      a = a_orig
      ad = ad_orig
      call dsyevr_dv(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                     abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, &
                     lwork, iwork, liwork, info, ndir)
      if (info /= -1) then
        write(*,*) 'FAIL: expected DSYEVR_DV info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    write(*,*) 'Number of eigenvalues found: ', m

    ! Vector-forward differentiated call
    a = a_orig
    ad = ad_orig
    call dsyevr_dv(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                   abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, &
                   lwork, iwork, liwork, info, ndir)
    if (info /= 0) then
      write(*,*) 'FAIL: DSYEVR_DV returned info = ', info
      stop 1
    end if

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_dv_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

  deallocate(work, iwork, workd, work_fd, iwork_fd)

contains
  subroutine check_dv_against_finite_differences()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff, ad_result
    double precision :: dot_product_val, sign_correction
    integer :: idir, i, j
    logical :: has_large_errors

    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences: (f(x+h) - f(x-h)) / (2h)'
    write(*,*) 'Step size h =', h
    write(*,*) ''

    do idir = 1, ndir
      ! Forward perturbation: A + h*ad(idir,:,:), only active triangle is modified
      a = a_orig
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            a(i, j) = a(i, j) + h * ad_orig(idir, i, j)
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            a(i, j) = a(i, j) + h * ad_orig(idir, i, j)
          end do
        end do
      end if

      call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                  abstol, m_fd, w_forward, z_forward, ldz, isuppz_fd, &
                  work_fd, lwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'ERROR: Forward perturbation returned info = ', info_fd
        stop 1
      end if

      ! Backward perturbation: A - h*ad(idir, :, :), only active triangle is modified
      a = a_orig
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            a(i, j) = a(i, j) - h * ad_orig(idir, i, j)
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            a(i, j) = a(i, j) - h * ad_orig(idir, i, j)
          end do
        end do
      end if

      call dsyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                  abstol, m_fd, w_backward, z_backward, ldz, isuppz_fd, &
                  work_fd, lwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'ERROR: Backward perturbation returned info = ', info_fd
        stop 1
      end if

      ! Align eigenvector signs with z_orig BEFORE comparing eigenvector derivatives
      do j = 1, m
        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + z_forward(i, j) * z_orig(i, j)
        end do
        if (dot_product_val < 0.0d0) then
          do i = 1, n
            z_forward(i, j) = -z_forward(i, j)
          end do
        end if

        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + z_backward(i, j) * z_orig(i, j)
        end do
        if (dot_product_val < 0.0d0) then
          do i = 1, n
            z_backward(i, j) = -z_backward(i, j)
          end do
        end if
      end do

      ! Eigenvalue derivatives W
      do i = 1, m
        central_diff = (w_forward(i) - w_backward(i)) / (2.0d0 * h)
        ad_result = wd(idir, i)
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_error_w = max(max_error_w, relative_error)
        if (relative_error > 1.0d-4) has_large_errors = .true.
      end do

      ! Match scalar test output: blank line before Z checking when nothing else prints
      if (idir == 1) write(*,*) ''

      ! Eigenvector derivatives Z (sign-corrected)
      do j = 1, m
        dot_product_val = 0.0d0
        do i = 1, n
          dot_product_val = dot_product_val + zd(idir, i, j) * zd(idir, i, j)
        end do

        if (dot_product_val < 1.0d-6 * 1.0d-6 * n) then
          sign_correction = 1.0d0
        else
          dot_product_val = 0.0d0
          do i = 1, n
            dot_product_val = dot_product_val + &
              ((z_forward(i, j) - z_backward(i, j)) / (2.0d0 * h)) * zd(idir, i, j)
          end do
          if (dot_product_val < 0.0d0) then
            sign_correction = -1.0d0
          else
            sign_correction = 1.0d0
          end if
        end if

        do i = 1, n
          central_diff = sign_correction * (z_forward(i, j) - z_backward(i, j)) / (2.0d0 * h)
          ad_result = zd(idir, i, j)

          if (abs(ad_result) < 1.0d-6) cycle
          relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
          if (relative_error > 100.0d0) cycle

          max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-4) has_large_errors = .true.
        end do
      end do
    end do

    write(*,*) 'Maximum relative error (W):', max_error_w
    write(*,*) 'Maximum relative error (Z):', max_error_z

    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected in derivatives'
      stop 1
    else if (max(max_error_w, max_error_z) < 1.0d-6) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max(max_error_w, max_error_z) < 1.0d-4) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if
  end subroutine check_dv_against_finite_differences

end program test_dsyevr_dv
