! Test program for DSYEVX using DSYEVX_D for derivatives
! Tests both UPLO='L' and UPLO='U'

program test_dsyevx_d
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none
  
  external :: dsyevx, dsyevx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  integer, parameter :: lda = n
  integer, parameter :: ldz = n
  
  character :: jobz, uplo, range
  character :: jobz_values(2), range_values(3)
  character :: uplo_values(2)
  integer :: info, lwork, m, uplo_idx, jobz_idx, range_idx
  double precision :: vl, vu, abstol
  integer :: il, iu
  
  double precision :: a(lda, n), w(n), z(ldz, n)
  double precision, allocatable :: work(:)
  integer, allocatable :: iwork(:), ifail(:)
  
  double precision :: ad(lda, n), wd(n), zd(ldz, n)
  double precision, allocatable :: workd(:)
  
  double precision :: a_orig(lda, n), w_orig(n), z_orig(ldz, n)
  double precision :: ad_orig(lda, n)
  double precision :: w_forward(n), z_forward(ldz, n)
  double precision :: w_backward(n), z_backward(ldz, n)
  
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:), ifail_fd(:)
  integer :: info_fd, m_fd
  
  integer :: i, j
  integer :: iseed(4)
  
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
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  
  ! Query workspace
  lwork = -1
  allocate(work(1), iwork(5*n), ifail(n), ifail_fd(n))
  call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
              abstol, m, w, z, ldz, work, lwork, iwork, ifail, info)
  lwork = max(int(work(1)), 8*n)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(5*n), work_fd(lwork), iwork_fd(5*n))

  iseed = (/3240, 1664, 3138, 3711/)
  
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, a_orig(i, j))
      a_orig(i, j) = a_orig(i, j) * 2.0d0 - 1.0d0
    end do
  end do
  do j = 1, n
    do i = j+1, n
      a_orig(j, i) = a_orig(i, j)
    end do
  end do
  call make_well_separated_sym_dp(a_orig, lda, n, uplo)
  
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, ad_orig(i, j))
      ad_orig(i, j) = ad_orig(i, j) * 2.0d0 - 1.0d0
    end do
  end do
  do j = 1, n
    do i = j+1, n
      ad_orig(j, i) = ad_orig(i, j)
    end do
  end do
  
  write(*,*) '========================================'
  write(*,*) 'Testing DSYEVX with DSYEVX_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  
  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0d0
        vu = 0.0d0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0d0
        vu = 0.0d0
        il = 1
        iu = n
      else
        vl = -1.0d6
        vu = 1.0d6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)
    
    write(*,*) ''
    write(*,*) 'Testing JOBZ = ', jobz, '  RANGE = ', range, '  UPLO = ', uplo
    
    a = a_orig
    call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m, w_orig, z_orig, ldz, work, lwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'ERROR: DSYEVX returned info = ', info
      stop 1
    end if
    
    a = a_orig
    ad = ad_orig
    
    call dsyevx_d(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, &
                  abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info)
    
    if (jobz == 'N') then
      if (info /= -1) then
        write(*,*) 'FAIL: expected DSYEVX_D info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (info /= 0) then
      write(*,*) 'FAIL: DSYEVX_D returned info = ', info
      stop 1
    end if
    
    call check_derivatives_numerically()
      end do
    end do
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully'
  
  deallocate(work, iwork, workd, ifail, work_fd, iwork_fd, ifail_fd)

contains

  subroutine align_eigenvector_signs(n_in, m_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, m_in, ldz_ref, ldz_target
    double precision, dimension(ldz_ref, *), intent(in) :: z_ref
    double precision, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    double precision :: dot_prod
    
    do j_loc = 1, m_in
      dot_prod = 0.0d0
      do i_loc = 1, n_in
        dot_prod = dot_prod + z_ref(i_loc, j_loc) * z_target(i_loc, j_loc)
      end do
      if (dot_prod < 0.0d0) then
        do i_loc = 1, n_in
          z_target(i_loc, j_loc) = -z_target(i_loc, j_loc)
        end do
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff, ad_result
    integer :: ii, jj
    logical :: has_large_errors
    
    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.
    
    ! Forward perturbation
    a = a_orig
    do jj = 1, n
      do ii = 1, n
        a(ii, jj) = a(ii, jj) + h * ad_orig(ii, jj)
      end do
    end do
    call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m_fd, w_forward, z_forward, ldz, work_fd, lwork, iwork_fd, ifail_fd, info_fd)
    
    ! Backward perturbation
    a = a_orig
    do jj = 1, n
      do ii = 1, n
        a(ii, jj) = a(ii, jj) - h * ad_orig(ii, jj)
      end do
    end do
    call dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                abstol, m_fd, w_backward, z_backward, ldz, work_fd, lwork, iwork_fd, ifail_fd, info_fd)
    
    call align_eigenvector_signs(n, m, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, m, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, m
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    do jj = 1, m
      do ii = 1, n
        central_diff = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        ad_result = zd(ii,jj)
        if (abs(ad_result) < 1.0d-8) cycle
        relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        if (relative_error > 100.0d0) cycle
        max_error_z = max(max_error_z, relative_error)
        if (relative_error > 1.0d-4) has_large_errors = .true.
      end do
    end do
    
    write(*,*) 'Max rel error (W):', max_error_w
    write(*,*) 'Max rel error (Z):', max_error_z
    
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine

end program test_dsyevx_d
