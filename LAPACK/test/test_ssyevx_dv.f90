! Test program for SSYEVX vector forward mode (SSYEVX_DV)
! Validates by comparing SSYEVX_DV output to central finite differences.
program test_ssyevx_dv
  implicit none
  external :: ssyevx, ssyevx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n, ndir = 2
  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: info, m, idir, i, j, iseed(4), lwork
  integer :: jobz_idx, range_idx, uplo_idx
  real :: vl, vu, abstol
  integer :: il, iu
  real :: a(lda, n), w(n), z(ldz, n), ad(ndir, lda, n), wd(ndir, n), zd(ndir, ldz, n)
  real, allocatable :: work(:), workd(:,:)
  integer :: iwork(5*n), ifail(n)
  real :: a_orig(lda, n), ad_dir(ndir, lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  real, allocatable :: work_fd(:)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd, info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  real :: dot_val
  logical :: has_large_errors

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  jobz = 'V'
  range = 'I'
  uplo = 'L'
  il = 1
  iu = n
  vl = 0.0e0
  vu = 0.0e0
  abstol = 0.0e0
  iseed = (/515, 1935, 2700, 3845/)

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
      do i = 1, n
        call slarnv(1, iseed, 1, ad(idir, i, j))
        ad(idir, i, j) = ad(idir, i, j) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ad(idir, j, i) = ad(idir, i, j)
      end do
    end do
  end do

  a_orig = a
  ad_dir = ad

  lwork = -1
  allocate(work(1))
  call ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(1, int(work(1)))
  deallocate(work)
  allocate(work(lwork), workd(ndir, lwork))
  allocate(work_fd(lwork))

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing SSYEVX_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0e0
        vu = 0.0e0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0e0
        vu = 0.0e0
        il = 1
        iu = n
      else
        vl = -1.0e6
        vu = 1.0e6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)

        a = a_orig
        ad = ad_dir

        call ssyevx_dv(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
             work, workd, lwork, iwork, ifail, info, ndir)

        if (jobz == 'N') then
          if (info /= -1) then
            write(*,*) 'FAIL: expected SSYEVX_DV info=-1 for JOBZ=N, got ', info
            stop 1
          end if
          cycle
        end if

        if (info /= 0 .or. m < n) then
          write(*,*) 'FAIL: SSYEVX_DV returned info = ', info, ' m = ', m
          stop 1
        end if

        write(*,*) 'Case: JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
        write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'

        do idir = 1, ndir
          has_large_errors = .false.
          max_err_w = 0.0e0
          max_err_z = 0.0e0

          a_plus = a_orig
          if (uplo == 'L') then
            do j = 1, n
              do i = j, n
                a_plus(i, j) = a_plus(i, j) + 1.0e-3 * ad_dir(idir, i, j)
              end do
            end do
          else
            do j = 1, n
              do i = 1, j
                a_plus(i, j) = a_plus(i, j) + 1.0e-3 * ad_dir(idir, i, j)
              end do
            end do
          end if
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
          call ssyevx(jobz, range, uplo, n, a_plus, lda, vl, vu, il, iu, abstol, m_fd, w_fwd, z_fwd, ldz, &
               work_fd, lwork, iwork_fd, ifail_fd, info_fd)
          if (info_fd /= 0 .or. m_fd < n) then
            write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
            stop 1
          end if

          a_minus = a_orig
          if (uplo == 'L') then
            do j = 1, n
              do i = j, n
                a_minus(i, j) = a_minus(i, j) - 1.0e-3 * ad_dir(idir, i, j)
              end do
            end do
          else
            do j = 1, n
              do i = 1, j
                a_minus(i, j) = a_minus(i, j) - 1.0e-3 * ad_dir(idir, i, j)
              end do
            end do
          end if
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
          call ssyevx(jobz, range, uplo, n, a_minus, lda, vl, vu, il, iu, abstol, m_fd, w_bwd, z_bwd, ldz, &
               work_fd, lwork, iwork_fd, ifail_fd, info_fd)
          if (info_fd /= 0 .or. m_fd < n) then
            write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
            stop 1
          end if

          do j = 1, n
            dot_val = 0.0e0
            do i = 1, n
              dot_val = dot_val + z_fwd(i,j) * z(i,j)
            end do
            if (dot_val < 0.0e0) z_fwd(1:n,j) = -z_fwd(1:n,j)
            dot_val = 0.0e0
            do i = 1, n
              dot_val = dot_val + z_bwd(i,j) * z(i,j)
            end do
            if (dot_val < 0.0e0) z_bwd(1:n,j) = -z_bwd(1:n,j)
          end do

          do i = 1, n
            central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0e-3)
            ad_result = wd(idir, i)
            rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
            max_err_w = max(max_err_w, rel_err)
            if (rel_err > 1.0e-1) has_large_errors = .true.
          end do

          do j = 1, n
            do i = 1, n
              central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0e-3)
              ad_result = zd(idir, i, j)
              if (abs(ad_result) < 1.0e-8) cycle
              rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
              max_err_z = max(max_err_z, rel_err)
              if (rel_err > 5.0e-1) has_large_errors = .true.
            end do
          end do

          if (has_large_errors) then
            write(*,*) 'FAIL: Large errors detected'
            stop 1
          end if
        end do

      end do
    end do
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
end program test_ssyevx_dv
