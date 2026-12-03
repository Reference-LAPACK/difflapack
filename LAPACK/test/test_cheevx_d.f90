! Test program for CHEEVX using CHEEVX_D for derivatives

program test_cheevx_d
  use test_precheck_common, only: make_well_separated_herm_cp
  implicit none
  
  integer, parameter :: n = 4
  integer, parameter :: lda = n
  integer, parameter :: ldz = n
  
  character :: jobz, uplo, range
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: info, lwork
  
  complex :: a(lda, n), z(ldz, n)
  real :: w(n)
  complex, allocatable :: work(:), workd(:), work_fd(:)
  
  integer :: m
  real :: vl, vu, abstol
  integer :: il, iu
  real :: rwork(7*n), rworkd(7*n), rwork_fd(7*n)
  integer :: iwork(5*n), ifail(n)
  complex :: z_local(ldz, n), zd_local(ldz, n)
  
  complex :: ad(lda, n), zd(ldz, n)
  real :: wd(n)
  
  complex :: a_orig(lda, n), ad_orig(lda, n)
  real :: w_forward(n), w_backward(n)
  complex :: z_forward(ldz, n), z_backward(ldz, n)
  integer :: info_fd
  
  integer :: i, j, uplo_idx, jobz_idx, range_idx
  integer :: iseed(4)
  ! option sets
  real :: rval1(1), rval2(1)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'

  jobz = 'V'
  range = 'A'
  uplo = 'L'
  
  ! Initialize range parameters
  vl = 0.0; vu = 0.0; il = 0; iu = 0; abstol = 0.0
  
  ! Query workspace
  lwork = -1
  allocate(work(1))
  call cheevx(jobz, 'A', uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z_local, ldz, work, lwork, rwork, iwork, ifail, info)
  lwork = int(real(work(1)))
  deallocate(work)
  allocate(work(lwork), workd(lwork), work_fd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing CHEEVX with CHEEVX_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n
  
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0
        vu = 0.0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0
        vu = 0.0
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
        iseed = (/2186, MOD(3701+(42 + 10*jobz_idx + 3*range_idx + uplo_idx)*7, 4096), MOD(612+(42 + 10*jobz_idx + 3*range_idx + uplo_idx)*13, 4096), 2*MOD(1070+(42 + 10*jobz_idx + 3*range_idx + uplo_idx)*19, 2048)+1/)
    
    a = (0.0e0, 0.0e0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, 0.0)
          else
            a(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, rval2(1) * 2.0e0 - 1.0e0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, 0.0)
          else
            a(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, rval2(1) * 2.0e0 - 1.0e0)
          end if
        end do
      end do
    end if
    call make_well_separated_herm_cp(a, lda, n, uplo)
    a_orig = a

    ad = (0.0e0, 0.0e0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            ad(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, 0.0)
          else
            ad(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, rval2(1) * 2.0e0 - 1.0e0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            ad(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, 0.0)
          else
            ad(i, j) = cmplx(rval1(1) * 2.0e0 - 1.0e0, rval2(1) * 2.0e0 - 1.0e0)
          end if
        end do
      end do
    end if
    ad_orig = ad
    
    write(*,*) ''
    write(*,*) 'Testing JOBZ =', jobz, ' RANGE =', range, ' UPLO =', uplo
    
    a = a_orig
    ad = ad_orig
    call cheevx_d(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, iwork, ifail, info)
    
    if (jobz == 'N') then
      if (info /= -1) then
        write(*,*) 'ERROR: expected CHEEVX_D info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (info /= 0) then
      write(*,*) 'ERROR: CHEEVX_D returned info =', info
      stop 1
    end if

    z_local = z

    call check_derivatives()

      end do
    end do
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

contains

  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: max_error_w, max_error_z, relative_error
    real :: central_diff_real, central_diff_imag, ad_result_real, ad_result_imag
    complex :: dot_prod
    integer :: i, j
    logical :: pass
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
    
    max_error_w = 0.0
    max_error_z = 0.0
    pass = .true.
    
    ! Forward perturbation
    a = a_orig
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          a(i, j) = a(i, j) + h * ad_orig(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          a(i, j) = a(i, j) + h * ad_orig(i, j)
        end do
      end do
    end if
    call cheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info)
    z_forward = z
    w_forward = w
    
    ! Backward perturbation
    a = a_orig
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          a(i, j) = a(i, j) - h * ad_orig(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          a(i, j) = a(i, j) - h * ad_orig(i, j)
        end do
      end do
    end if
    call cheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info)
    z_backward = z
    w_backward = w
    
    ! Phase alignment (use z_local — the original eigenvectors saved before FD calls)
    do j = 1, n
      dot_prod = (0.0e0, 0.0e0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_local(i,j)) * z_forward(i,j)
      end do
      if (abs(dot_prod) > 1.0e-5) then
        z_forward(:,j) = z_forward(:,j) * conjg(dot_prod) / abs(dot_prod)
      end if

      dot_prod = (0.0e0, 0.0e0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_local(i,j)) * z_backward(i,j)
      end do
      if (abs(dot_prod) > 1.0e-5) then
        z_backward(:,j) = z_backward(:,j) * conjg(dot_prod) / abs(dot_prod)
      end if
    end do
    
    do i = 1, n
      central_diff_real = (w_forward(i) - w_backward(i)) / (2.0 * h)
      ad_result_real = wd(i)
      relative_error = abs(central_diff_real - ad_result_real) / max(abs(ad_result_real), 1.0e-5)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 5.0e-2) pass = .false.
    end do
    
    do j = 1, n
      do i = 1, n
        central_diff_real = real(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        central_diff_imag = aimag(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        ad_result_real = real(zd(i,j))
        ad_result_imag = aimag(zd(i,j))
        
        if (abs(ad_result_real) > 1.0e-3) then
          relative_error = abs(central_diff_real - ad_result_real) / abs(ad_result_real)
          max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e-2) pass = .false.
        end if
        if (abs(ad_result_imag) > 1.0e-3) then
          relative_error = abs(central_diff_imag - ad_result_imag) / abs(ad_result_imag)
          max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e-2) pass = .false.
        end if
      end do
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (Z):', max_error_z
    if (pass) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
    
  end subroutine check_derivatives

end program test_cheevx_d
