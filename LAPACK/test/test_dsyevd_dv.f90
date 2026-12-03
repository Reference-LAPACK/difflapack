! Test program for DSYEVD vector forward mode (DSYEVD_DV)
! Validates by comparing DSYEVD_DV output to central finite differences.
! Pattern follows test_dsyev_dv.f90: uplo-aware AD init, eigengap precheck, sign correction.
program test_dsyevd_dv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none
  external :: dsyevd, dsyevd_dv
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
  character :: jobz_values(2), uplo_values(2)
  integer :: jobz_idx, uplo_idx
  integer :: info, m, idir, i, j, iseed(4), lwork, liwork
  double precision :: a(lda, n), w(n), ad(ndir, lda, n), wd(ndir, n)
  double precision :: ad_orig(ndir, lda, n)
  double precision :: z_orig(lda, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:), iwork_fd(:)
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
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dsyevd(jobz, 'L', n, a, lda, w, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  max_err_w_all = 0.0d0
  max_err_z_all = 0.0d0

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

      write(*,'(1x,a)') '----------------------------------------'
      write(*,'(1x,a,a1,a,a1)') 'JOBZ = ', jobz, '  UPLO = ', uplo
      write(*,'(1x,a)') '----------------------------------------'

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
      ad_orig = ad

      a = a_orig
      call dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
      if (info /= 0) then
        write(*,*) 'ERROR: DSYEVD returned info = ', info
        stop 1
      end if
      if (jobz == 'V') then
        z_orig = a
      end if

      if (has_tiny_eigengap_real_dp(w, n)) then
        write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
        stop 0
      end if

      a = a_orig
      ad = ad_orig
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
      write(*,'(1x,a)') 'DSYEVD_DV completed successfully'
      write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
      write(*,'(1x,a,es15.8)') 'Step size h = ', h
      write(*,'(1x,a)') ''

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
        call dsyevd(jobz, uplo, n, a_plus, lda, w_fwd, work_fd, lwork, iwork_fd, liwork, info_fd)
        if (info_fd /= 0) then
          write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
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
        call dsyevd(jobz, uplo, n, a_minus, lda, w_bwd, work_fd, lwork, iwork_fd, liwork, info_fd)
        if (info_fd /= 0) then
          write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
          stop 1
        end if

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
          rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
          max_err_w = max(max_err_w, rel_err)
          if (rel_err > 1.0d-4) has_large_errors = .true.
        end do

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
          write(*,*) 'FAIL: Large errors detected in derivatives'
          stop 1
        end if
      end do
    end do
  end do

  write(*,*) 'Maximum relative error (W):', max_err_w_all
  write(*,*) 'Maximum relative error (Z):', max_err_z_all
  if (max(max_err_w_all, max_err_z_all) < 1.0d-6) then
    write(*,*) 'PASS: Derivatives are accurate to machine precision'
  else if (max(max_err_w_all, max_err_z_all) < 1.0d-4) then
    write(*,*) 'PASS: Derivatives are reasonably accurate'
  else
    write(*,*) 'WARNING: Derivatives may have significant errors'
  end if
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_dsyevd_dv
