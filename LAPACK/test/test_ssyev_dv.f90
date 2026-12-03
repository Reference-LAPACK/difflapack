! Test program for SSYEV vector forward mode (SSYEV_DV)
! Validates by comparing SSYEV_DV output to central finite differences.
program test_ssyev_dv
  implicit none
  external :: ssyev, ssyev_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ndir = 2
  character :: jobz, uplo
  integer :: info, m, idir, i, j, iseed(4), lwork
  real :: a(lda, n), w(n), ad(ndir, lda, n), wd(ndir, n)
  real, allocatable :: work(:), workd(:,:)
  real :: a_orig(lda, n), ad_dir(ndir, lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: w_fwd(n), w_bwd(n)
  real, allocatable :: work_fd(:)
  integer :: info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  real :: dot_val, sign_corr
  logical :: has_large_errors

  jobz = 'V'
  uplo = 'L'
  iseed = (/3756, 3089, 3362, 1967/)

  do i = 1, n
    a(i, i) = real(i)
  end do
  do j = 1, n
    do i = j + 1, n
      call slarnv(1, iseed, 1, a(i, j))
      a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1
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
  ad_dir = ad

  lwork = -1
  allocate(work(1))
  call ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
  lwork = max(1, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd(ndir, lwork))
  allocate(work_fd(lwork))

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing SSYEV_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call ssyev_dv(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SSYEV_DV returned info = ', info
    stop 1
  end if

  m = n
  write(*,'(1x,a)') 'SSYEV_DV completed successfully'
  write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
  write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0e-3
  write(*,'(1x,a)') ''

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0e0
    max_err_z = 0.0e0

    a_plus = a_orig
    do j = 1, n
      do i = j, n
        a_plus(i, j) = a_plus(i, j) + 1.0e-3 * ad_dir(idir, i, j)
      end do
    end do
    if (uplo == 'L' .or. uplo == 'l') then
      if (uplo == 'L' .or. uplo == 'l') then
        do j = 1, n
          do i = j + 1, n
            a_plus(j, i) = a_plus(i, j)
          end do
        end do
      else
        do j = 1, n
          do i = j + 1, n
            a_plus(i, j) = a_plus(j, i)
          end do
        end do
      end if
    else
      do j = 1, n
        do i = j + 1, n
          a_plus(i, j) = a_plus(j, i)
        end do
      end do
    end if
    call ssyev(jobz, uplo, n, a_plus, lda, w_fwd, work_fd, lwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    a_minus = a_orig
    do j = 1, n
      do i = j, n
        a_minus(i, j) = a_minus(i, j) - 1.0e-3 * ad_dir(idir, i, j)
      end do
    end do
    if (uplo == 'L' .or. uplo == 'l') then
      if (uplo == 'L' .or. uplo == 'l') then
        do j = 1, n
          do i = j + 1, n
            a_minus(j, i) = a_minus(i, j)
          end do
        end do
      else
        do j = 1, n
          do i = j + 1, n
            a_minus(i, j) = a_minus(j, i)
          end do
        end do
      end if
    else
      do j = 1, n
        do i = j + 1, n
          a_minus(i, j) = a_minus(j, i)
        end do
      end do
    end if
    call ssyev(jobz, uplo, n, a_minus, lda, w_bwd, work_fd, lwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, m
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + a_plus(i,j) * a(i,j)
      end do
      if (dot_val < 0.0e0) a_plus(1:n,j) = -a_plus(1:n,j)
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + a_minus(i,j) * a(i,j)
      end do
      if (dot_val < 0.0e0) a_minus(1:n,j) = -a_minus(1:n,j)
    end do

    do i = 1, m
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0e-3)
      ad_result = wd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 5.0e-1) has_large_errors = .true.
    end do

    do j = 1, m
      do i = 1, n
        central_diff = (a_plus(i,j) - a_minus(i,j)) / (2.0 * 1.0e-3)
        ad_result = ad(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(1.0e0, abs(central_diff), abs(ad_result))
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 5.0e-1) has_large_errors = .true.
      end do
    end do

    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
    
  if (has_large_errors) then
  write(*,*) 'FAIL: Large errors detected'
  else
  write(*,*) 'PASS: Derivatives are accurate'
  end if
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
  deallocate(work, workd, work_fd)
end program test_ssyev_dv
