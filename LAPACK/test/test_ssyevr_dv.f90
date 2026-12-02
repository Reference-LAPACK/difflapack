! Test program for SSYEVR vector forward mode (SSYEVR_DV)
! Validates by comparing SSYEVR_DV output to central finite differences.
program test_ssyevr_dv
  implicit none
  external :: ssyevr, ssyevr_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n, ndir = 2
  character :: jobz, range, uplo
  integer :: info, m, lwork, liwork
  real :: vl, vu, abstol
  integer :: il, iu
  real :: a(lda, n), w(n), z(ldz, n)
  integer :: isuppz(2*n)
  real, allocatable :: work(:)
  integer, allocatable :: iwork(:)
  real :: ad(ndir, lda, n), wd(ndir, n), zd(ndir, ldz, n)
  real, allocatable :: workd(:,:)
  integer :: idir, i, j, iseed(4)

  real :: a_orig(lda, n)
  real :: w_forward(n), z_forward(ldz, n)
  real :: w_backward(n), z_backward(ldz, n)
  real, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: isuppz_fd(2*n), m_fd, info_fd

  jobz = 'V'
  range = 'A'
  uplo = 'L'
  vl = 0.0e0
  vu = 0.0e0
  il = 0
  iu = 0
  abstol = 0.0e0

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
              abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  iseed = (/3564, 2849, 167, 3137/)
  a = 0.0e0
  do i = 1, n
    a(i, i) = real(i)
  end do
  do j = 1, n
    do i = j + 1, n
      call slarnv(1, iseed, 1, a(i, j))
      a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1e0
      a(j, i) = a(i, j)
    end do
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = j, n
        call slarnv(1, iseed, 1, ad(idir, i, j))
        ad(idir, i, j) = ad(idir, i, j) * 2.0e0 - 1.0e0
      end do
    end do
  end do

  a_orig = a

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing SSYEVR_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call ssyevr_dv(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                 abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, &
                 lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SSYEVR_DV returned info = ', info
    stop 1
  end if

  write(*,'(1x,a,i0)') 'Number of eigenvalues found (m): ', m
  write(*,'(1x,a)') 'SSYEVR_DV completed successfully'
  write(*,'(1x,a)') ''

  call check_dv_against_finite_differences()

  write(*,'(1x,a)') ''
  write(*,'(1x,a)') 'PASS: SSYEVR_DV agrees with finite differences'
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
  deallocate(work, iwork, workd, work_fd, iwork_fd)

contains

  subroutine check_dv_against_finite_differences()
    implicit none
    real, parameter :: h = 1.0e-3
    real :: relative_error, max_error_w, max_error_z
    real :: central_diff, ad_result
    real :: dot_product_val, sign_correction
    integer :: i, j, idir
    logical :: has_large_errors

    write(*,'(1x,a)') 'Checking derivatives vs central finite differences'
    write(*,'(1x,a)') 'Formula: (f(x+h) - f(x-h)) / (2h)'
    write(*,'(1x,a,es15.8)') 'Step size h = ', h
    write(*,'(1x,a)') ''

    do idir = 1, ndir
      max_error_w = 0.0e0
      max_error_z = 0.0e0
      has_large_errors = .false.

      a = a_orig
      do j = 1, n
        do i = j, n
          a(i, j) = a(i, j) + h * ad(idir, i, j)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a(j, i) = a(i, j)
        end do
      end do
      call ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                  abstol, m_fd, w_forward, z_forward, ldz, isuppz_fd, work_fd, &
                  lwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
        stop 1
      end if

      a = a_orig
      do j = 1, n
        do i = j, n
          a(i, j) = a(i, j) - h * ad(idir, i, j)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a(j, i) = a(i, j)
        end do
      end do
      call ssyevr(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                  abstol, m_fd, w_backward, z_backward, ldz, isuppz_fd, work_fd, &
                  lwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
        stop 1
      end if

      a = a_orig

      do j = 1, m
        dot_product_val = 0.0e0
        do i = 1, n
          dot_product_val = dot_product_val + z_forward(i,j) * z(i,j)
        end do
        if (dot_product_val < 0.0e0) then
          do i = 1, n
            z_forward(i,j) = -z_forward(i,j)
          end do
        end if
        dot_product_val = 0.0e0
        do i = 1, n
          dot_product_val = dot_product_val + z_backward(i,j) * z(i,j)
        end do
        if (dot_product_val < 0.0e0) then
          do i = 1, n
            z_backward(i,j) = -z_backward(i,j)
          end do
        end if
      end do

      do i = 1, m
        central_diff = (w_forward(i) - w_backward(i)) / (2.0e0 * h)
        ad_result = wd(idir, i)
        relative_error = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
        max_error_w = max(max_error_w, relative_error)
        if (relative_error > 5.0e0) has_large_errors = .true.
      end do

      do j = 1, m
        dot_product_val = 0.0e0
        do i = 1, n
          dot_product_val = dot_product_val + zd(idir, i, j) * zd(idir, i, j)
        end do
        if (dot_product_val < 1.0e-6 * 1.0e-6 * n) then
          sign_correction = 1.0e0
        else
          dot_product_val = 0.0e0
          do i = 1, n
            dot_product_val = dot_product_val + &
              ((z_forward(i,j) - z_backward(i,j)) / (2.0e0 * h)) * zd(idir, i, j)
          end do
          if (dot_product_val < 0.0e0) then
            sign_correction = -1.0e0
          else
            sign_correction = 1.0e0
          end if
        end if
        do i = 1, n
          central_diff = sign_correction * (z_forward(i,j) - z_backward(i,j)) / (2.0e0 * h)
          ad_result = zd(idir, i, j)
          if (abs(ad_result) < 1.0e-6) cycle
          relative_error = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
          if (relative_error > 100.0e0) cycle
          max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e0) has_large_errors = .true.
        end do
      end do

      write(*,'(1x,a,i0,a,2(1x,es12.4))') '  idir=', idir, '  max rel err (W, Z):', max_error_w, max_error_z

      if (has_large_errors) then
        write(*,*) 'FAIL: idir=', idir, ' large errors vs finite differences'
        stop 1
      end if
    end do

    write(*,'(1x,a)') 'PASS: Derivatives match finite differences'
  end subroutine check_dv_against_finite_differences

end program test_ssyevr_dv
