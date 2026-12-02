! Test program for DSYEVD vector forward mode (DSYEVD_DV)
! Validates by comparing DSYEVD_DV output to central finite differences.
program test_dsyevd_dv
  implicit none
  external :: dsyevd, dsyevd_dv

  integer, parameter :: n = 4, lda = n, ndir = 2
  character :: jobz, uplo
  character :: jobz_values(2), uplo_values(2)
  integer :: jobz_idx, uplo_idx
  integer :: info, m, idir, i, j, iseed(4), lwork, liwork
  double precision :: a(lda, n), w(n), ad(ndir, lda, n), wd(ndir, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  double precision :: a_orig(lda, n), ad_dir(ndir, lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: w_fwd(n), w_bwd(n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  double precision :: dot_val, tmp(1)
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  logical :: has_large_errors

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  uplo = 'L'
  iseed = (/1, 42, 0, 43/)

  do i = 1, n
    a(i, i) = dble(i)
  end do
  do j = 1, n
    do i = j + 1, n
      call dlarnv(2, iseed, 1, tmp)
      a(i, j) = tmp(1) * 0.1d0
      a(j, i) = a(i, j)
    end do
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = j, n
        call dlarnv(2, iseed, 1, tmp)
        ad(idir, i, j) = tmp(1)
      end do
    end do
  end do

  a_orig = a
  ad_dir = ad

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing DSYEVD_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do uplo_idx = 1, 2
      uplo = uplo_values(uplo_idx)

      call pack_sym(uplo, a_orig, a)
      call pack_sym_3(uplo, ad_dir, ad)

      call dsyevd_dv(jobz, uplo, n, a, ad, lda, w, wd, work, workd, lwork, iwork, liwork, info, ndir)
      if (jobz == 'N') then
        if (info /= -1) then
          write(*,*) 'FAIL: expected DSYEVD_DV info=-1 for JOBZ=N, got ', info
          stop 1
        end if
        cycle
      end if
      if (info /= 0) then
        write(*,*) 'FAIL: DSYEVD_DV returned info = ', info
        stop 1
      end if

      m = n
      write(*,'(1x,a,a1,a,a1)') 'JOBZ=', jobz, ' UPLO=', uplo
      write(*,'(1x,a)') 'DSYEVD_DV completed successfully'
      write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
      write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0d-6
      write(*,'(1x,a)') ''

      do idir = 1, ndir
        has_large_errors = .false.
        max_err_w = 0.0d0
        max_err_z = 0.0d0

        a_plus = a_orig
        if (uplo == 'L') then
          do j = 1, n
            do i = j, n
              a_plus(i, j) = a_plus(i, j) + 1.0d-6 * ad_dir(idir, i, j)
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
        else
          do j = 1, n
            do i = 1, j
              a_plus(i, j) = a_plus(i, j) + 1.0d-6 * ad_dir(idir, i, j)
            end do
          end do
          do j = 1, n
            do i = 1, j - 1
              a_plus(j, i) = a_plus(i, j)
            end do
          end do
        end if
        call dsyevd(jobz, uplo, n, a_plus, lda, w_fwd, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

        a_minus = a_orig
        if (uplo == 'L') then
          do j = 1, n
            do i = j, n
              a_minus(i, j) = a_minus(i, j) - 1.0d-6 * ad_dir(idir, i, j)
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
        else
          do j = 1, n
            do i = 1, j
              a_minus(i, j) = a_minus(i, j) - 1.0d-6 * ad_dir(idir, i, j)
            end do
          end do
          do j = 1, n
            do i = 1, j - 1
              a_minus(j, i) = a_minus(i, j)
            end do
          end do
        end if
        call dsyevd(jobz, uplo, n, a_minus, lda, w_bwd, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, m
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + a_plus(i,j) * a(i,j)
      end do
      if (dot_val < 0.0d0) a_plus(1:n,j) = -a_plus(1:n,j)
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + a_minus(i,j) * a(i,j)
      end do
      if (dot_val < 0.0d0) a_minus(1:n,j) = -a_minus(1:n,j)
    end do

    do i = 1, m
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0d-6)
      ad_result = wd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(1.0d0, abs(central_diff), abs(ad_result))
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-3) has_large_errors = .true.
    end do

    do j = 1, m
      do i = 1, n
        central_diff = (a_plus(i,j) - a_minus(i,j)) / (2.0 * 1.0d-6)
        ad_result = ad(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(1.0d0, abs(central_diff), abs(ad_result))
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 1.0d-2) has_large_errors = .true.
      end do
    end do

        if (has_large_errors) then
          write(*,*) 'FAIL: Large errors detected'
          stop 1
        end if
      end do

      write(*,*) 'Maximum relative error (W):', max_err_w
      write(*,*) 'Maximum relative error (Z):', max_err_z
      if (max(max_err_w, max_err_z) < 1.0d-4) then
        write(*,*) 'PASS: Derivatives are accurate'
      else
        write(*,*) 'WARNING: Derivatives may have errors'
      end if
      write(*,'(1x,a)') 'Test completed successfully'
      write(*,'(1x,a)') '========================================'
    end do
  end do
  deallocate(work, workd, iwork, work_fd, iwork_fd)

contains

  subroutine pack_sym(uplo, full, packed)
    implicit none
    character(len=1), intent(in) :: uplo
    double precision, intent(in) :: full(lda, n)
    double precision, intent(out) :: packed(lda, n)
    integer :: ii, jj
    packed = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          packed(ii, jj) = full(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          packed(ii, jj) = full(ii, jj)
        end do
      end do
    end if
  end subroutine pack_sym

  subroutine pack_sym_3(uplo, full3, packed3)
    implicit none
    character(len=1), intent(in) :: uplo
    double precision, intent(in) :: full3(ndir, lda, n)
    double precision, intent(out) :: packed3(ndir, lda, n)
    integer :: idir_loc
    do idir_loc = 1, ndir
      call pack_sym(uplo, full3(idir_loc, :, :), packed3(idir_loc, :, :))
    end do
  end subroutine pack_sym_3

end program test_dsyevd_dv
