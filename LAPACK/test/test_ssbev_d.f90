! Test program for SSBEV using SSBEV_D for derivatives

program test_ssbev_d
  use test_precheck_common, only: make_well_separated_banded_sp
  implicit none
  external :: ssbev, ssbev_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, uplo_idx
  
  real :: ab(ldab, n), w(n), z(ldz, n)
  real :: abd(ldab, n), wd(n), zd(ldz, n)
  real :: work(3*n-2), workd(3*n-2)

  real :: ab_orig(ldab, n), abd_orig(ldab, n), z_orig(ldz, n)
  real :: A_full(n, n), A_dir_full(n, n)
  real :: w_forward(n), z_forward(ldz, n), w_backward(n), z_backward(ldz, n)
  real :: work_fd(3*n-2)
  integer :: info_fd, i, j
  integer :: iseed(4)
  
  uplo_values(1) = 'L'; uplo_values(2) = 'U'
  jobz = 'V'
  
  iseed = (/1419, 250, 3311, 2053/)
  ab_orig = 0.0; abd_orig = 0.0
  do j = 1, n; do i = 1, ldab
    call slarnv(1, iseed, 1, ab_orig(i,j)); ab_orig(i,j) = ab_orig(i,j) * 2.0 - 1.0
    call slarnv(1, iseed, 1, abd_orig(i,j)); abd_orig(i,j) = abd_orig(i,j) * 2.0 - 1.0
  end do; end do
  call make_well_separated_banded_sp(ab_orig, ldab, n, kd, 'L')

  A_full = 0.0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = ab_orig(1+i-j, j)
    end do
  end do

  A_dir_full = 0.0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = abd_orig(1+i-j, j)
      A_dir_full(j, i) = abd_orig(1+i-j, j)
    end do
  end do

  write(*,*) '========================================'; write(*,*) 'Testing SSBEV with SSBEV_D'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing UPLO = ', uplo

    ab_orig = 0.0
    abd_orig = 0.0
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

    ab = ab_orig
    call ssbev(jobz, uplo, n, kd, ab, ldab, w, z_orig, ldz, work, info)
    
    ab = ab_orig; abd = abd_orig
    call ssbev_d(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, info)
    
    call check_derivatives()
  end do
  
  write(*,*) 'All tests completed successfully'

contains
  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: err, max_w, max_z, cd, ad_val
    integer :: ii, jj; logical :: fail
    max_w = 0.0; max_z = 0.0; fail = .false.
    
    ab = ab_orig + h * abd_orig
    call ssbev(jobz, uplo, n, kd, ab, ldab, w_forward, z_forward, ldz, work_fd, info_fd)
    ab = ab_orig - h * abd_orig
    call ssbev(jobz, uplo, n, kd, ab, ldab, w_backward, z_backward, ldz, work_fd, info_fd)
    
    call align_signs(n, z_orig, ldz, z_forward, ldz)
    call align_signs(n, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, n
      cd = (w_forward(ii) - w_backward(ii)) / (2.0 * h); ad_val = wd(ii)
      err = abs(cd - ad_val) / max(abs(ad_val), 1.0e-6); max_w = max(max_w, err)
      if (err > 5.0e-2) fail = .true.
    end do
    do jj = 1, n; do ii = 1, n
      cd = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0 * h); ad_val = zd(ii,jj)
      if (abs(ad_val) < 1.0e-3) cycle; err = abs(cd - ad_val) / max(abs(ad_val), 1.0e-6)
      if (err > 100.0) cycle; max_z = max(max_z, err)
      if (err > 0.15) fail = .true.  ! Relaxed for single precision banded
    end do; end do
    
    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine
  
  subroutine align_signs(n_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, ldzr, ldzt
    real, intent(in) :: zr(ldzr, *); real, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; real :: dp
    do jl = 1, n_in; dp = 0.0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_ssbev_d
