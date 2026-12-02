! Test program for SSYEVD vector forward mode (SSYEVD_DV)
! Validates by comparing SSYEVD_DV output to central finite differences.
program test_ssyevd_dv
  implicit none
  external :: ssyevd, ssyevd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ndir = 2
  character :: jobz, uplo
  integer :: info, m, idir, i, j, iseed(4), lwork, liwork
  real :: a(lda, n), w(n), ad(ndir, lda, n), wd(ndir, n)
  real, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  real :: a_orig(lda, n), ad_dir(ndir, lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: w_fwd(n), w_bwd(n)
  real, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  real :: dot_val
  logical :: has_large_errors

  jobz = 'V'
  uplo = 'L'
  iseed = (/355, 179, 4017, 3793/)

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
  liwork = -1
  allocate(work(1), iwork(1))
  call ssyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing SSYEVD_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call ssyevd_dv(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SSYEVD_DV returned info = ', info
    stop 1
  end if

  m = n
  write(*,'(1x,a)') 'SSYEVD_DV completed successfully'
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
    call ssyevd(jobz, uplo, n, a_plus, lda, w_fwd, work_fd, lwork, iwork_fd, liwork, info_fd)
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
    call ssyevd(jobz, uplo, n, a_minus, lda, w_bwd, work_fd, lwork, iwork_fd, liwork, info_fd)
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
      write(*,*) 'FAIL: idir=', idir, ' large errors vs finite differences'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w; write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_ssyevd_dv
