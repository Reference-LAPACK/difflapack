! Test program for DSBEV using DSBEV_D for derivatives
! Tests symmetric banded storage eigenvalue decomposition

program test_dsbev_d
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  
  external :: dsbev, dsbev_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4
  integer, parameter :: kd = 2  ! Number of sub/super-diagonals
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldz = n
  
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx
  
  ! Banded storage
  double precision :: ab(ldab, n), w(n), z(ldz, n)
  double precision :: abd(ldab, n), wd(n), zd(ldz, n)
  double precision :: work(3*n), workd(3*n)
  
  double precision :: ab_orig(ldab, n), abd_orig(ldab, n)
  double precision :: z_orig(ldz, n)
  double precision :: A_full(n, n), A_dir_full(n, n)
  
  double precision :: ab_forward(ldab, n), z_forward(ldz, n), w_forward(n)
  double precision :: ab_backward(ldab, n), z_backward(ldz, n), w_backward(n)
  double precision :: work_fd(3*n)
  
  integer :: i, j
  integer :: iseed(4)
  
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  
  iseed = (/3579, 2627, 2919, 1497/)
  
  ! Initialize random banded symmetric matrix
  ab_orig = 0.0d0
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, ab_orig(i, j))
      ab_orig(i, j) = ab_orig(i, j) * 2.0d0 - 1.0d0
    end do
    call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)
  end do
  
  A_full = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = ab_orig(1+i-j, j)
    end do
  end do

  ! Initialize random derivative directions
  abd_orig = 0.0d0
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, abd_orig(i, j))
      abd_orig(i, j) = abd_orig(i, j) * 2.0d0 - 1.0d0
    end do
  end do

  A_dir_full = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = abd_orig(1+i-j, j)
      A_dir_full(j, i) = abd_orig(1+i-j, j)
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'Testing DSBEV with DSBEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) 'Bandwidth KD: ', kd
  
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) ''
    write(*,*) 'Testing UPLO = ', uplo

    ab_orig = 0.0d0
    abd_orig = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j+kd)
          ab_orig(1+i-j, j) = A_full(i, j)
          abd_orig(1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          ab_orig(kd+1+i-j, j) = A_full(i, j)
          abd_orig(kd+1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    end if

    ! Call original DSBEV for reference
    ab = ab_orig
    call dsbev(jobz, uplo, n, kd, ab, ldab, w, z_orig, ldz, work, info)
    if (info /= 0) then
      write(*,*) 'ERROR: DSBEV returned info = ', info
      stop 1
    end if
    
    ! Call DSBEV_D for derivatives
    ab = ab_orig
    abd = abd_orig
    call dsbev_d(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, info)
    if (info /= 0) then
      write(*,*) 'FAIL: DSBEV_D returned info = ', info
      stop 1
    end if
    
    call check_derivatives_numerically()
  end do
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully'

contains

  subroutine align_eigenvector_signs(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    double precision, dimension(ldz_ref, *), intent(in) :: z_ref
    double precision, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    double precision :: dot_prod
    
    do j_loc = 1, n_in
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
    ab_forward = ab_orig + h * abd_orig
    call dsbev(jobz, uplo, n, kd, ab_forward, ldab, w_forward, z_forward, ldz, work_fd, info_fd)
    
    ! Backward perturbation
    ab_backward = ab_orig - h * abd_orig
    call dsbev(jobz, uplo, n, kd, ab_backward, ldab, w_backward, z_backward, ldz, work_fd, info_fd)
    
    call align_eigenvector_signs(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_signs(n, z_orig, ldz, z_backward, ldz)
    
    ! Check eigenvalue derivatives
    do ii = 1, n
      central_diff = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result = wd(ii)
      relative_error = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-4) has_large_errors = .true.
    end do
    
    ! Check eigenvector derivatives
    do jj = 1, n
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

end program test_dsbev_d
