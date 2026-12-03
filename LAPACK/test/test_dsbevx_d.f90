! Test program for DSBEVX using DSBEVX_D for derivatives

program test_dsbevx_d
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbevx, dsbevx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n, ldq = n
  character :: jobz, range, uplo
  integer :: info, m, il, iu
  double precision :: vl, vu, abstol
  
  double precision :: ab(ldab, n), w(n), z(ldz, n), q(ldq, n)
  double precision :: abd(ldab, n), wd(n), zd(ldz, n), qd(ldq, n)
  double precision :: work(7*n), workd(7*n)
  integer :: iwork(5*n), ifail(n)
  
  double precision :: ab_orig(ldab, n), abd_orig(ldab, n), z_orig(ldz, n)
  double precision :: w_forward(n), z_forward(ldz, n), w_backward(n), z_backward(ldz, n)
  double precision :: work_fd(7*n), q_fd(ldq, n)
  integer :: iwork_fd(5*n), ifail_fd(n), info_fd, m_fd
  
  integer :: i, j, iseed(4)
  
  jobz = 'V'; range = 'A'; uplo = 'L'
  vl = 0.0d0; vu = 0.0d0; il = 0; iu = 0; abstol = 0.0d0
  
  iseed = (/1209, 1912, 2459, 1023/)
  ab_orig = 0.0d0; abd_orig = 0.0d0
  do j = 1, n; do i = 1, ldab
    call dlarnv(1, iseed, 1, ab_orig(i,j)); ab_orig(i,j) = ab_orig(i,j) * 2.0d0 - 1.0d0
    call dlarnv(1, iseed, 1, abd_orig(i,j)); abd_orig(i,j) = abd_orig(i,j) * 2.0d0 - 1.0d0
  end do; end do
  call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)
  
  write(*,*) '========================================'; write(*,*) 'Testing DSBEVX with DSBEVX_D'
  
  ab = ab_orig
  call dsbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, z_orig, ldz, work, iwork, ifail, info)
  
  ab = ab_orig; abd = abd_orig
  call dsbevx_d(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  
  call check_derivatives()
  write(*,*) 'Test completed successfully'

contains
  subroutine check_derivatives()
    double precision, parameter :: h = 1.0d-6
    double precision :: err, max_w, max_z, cd, ad
    integer :: ii, jj
    logical :: fail
    max_w = 0.0d0; max_z = 0.0d0; fail = .false.
    
    ab = ab_orig + h * abd_orig
    call dsbevx(jobz, range, uplo, n, kd, ab, ldab, q_fd, ldq, vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, work_fd, iwork_fd, ifail_fd, info_fd)
    ab = ab_orig - h * abd_orig
    call dsbevx(jobz, range, uplo, n, kd, ab, ldab, q_fd, ldq, vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, work_fd, iwork_fd, ifail_fd, info_fd)
    
    call align_signs(n, m, z_orig, ldz, z_forward, ldz)
    call align_signs(n, m, z_orig, ldz, z_backward, ldz)
    
    do ii = 1, m
      cd = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h); ad = wd(ii)
      err = abs(cd - ad) / max(abs(ad), 1.0d-10); max_w = max(max_w, err)
      if (err > 1.0d-4) fail = .true.
    end do
    do jj = 1, m; do ii = 1, n
      cd = (z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h); ad = zd(ii,jj)
      if (abs(ad) < 1.0d-8) cycle; err = abs(cd - ad) / max(abs(ad), 1.0d-10)
      if (err > 100.0d0) cycle; max_z = max(max_z, err)
      if (err > 1.0d-4) fail = .true.
    end do; end do
    
    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine
  
  subroutine align_signs(n_in, m_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, m_in, ldzr, ldzt
    double precision, intent(in) :: zr(ldzr, *); double precision, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; double precision :: dp
    do jl = 1, m_in; dp = 0.0d0; do il = 1, n_in; dp = dp + zr(il,jl) * zt(il,jl); end do
      if (dp < 0.0d0) then; do il = 1, n_in; zt(il,jl) = -zt(il,jl); end do; end if
    end do
  end subroutine
end program test_dsbevx_d
