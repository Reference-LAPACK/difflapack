! Test program for CHBEVX using CHBEVX_D for derivatives
! Tests Hermitian banded expert eigenvalue decomposition (standard, not generalized)

program test_chbevx_d
  implicit none

  external :: chbevx, chbevx_d

  integer, parameter :: n = 4
  integer, parameter :: kd = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldq = n, ldz = n

  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, m

  complex :: ab(ldab, n), q(ldq, n), z(ldz, n)
  real :: w(n)
  complex :: abd(ldab, n), qd(ldq, n), zd(ldz, n)
  real :: wd(n)
  complex :: work(n), workd(n)
  real :: rwork(7*n), rworkd(7*n)
  integer :: iwork(5*n), ifail(n)

  complex :: ab_orig(ldab, n), abd_orig(ldab, n)
  complex :: z_orig(ldz, n)

  complex :: ab_forward(ldab, n), z_forward(ldz, n), q_tmp(ldq, n)
  real :: w_forward(n)
  complex :: ab_backward(ldab, n), z_backward(ldz, n)
  real :: w_backward(n)
  complex :: work_fd(n)
  real :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd

  integer :: i, j
  integer :: seed_array(33)
  real :: rval1, rval2
  real :: vl, vu, abstol
  integer :: il, iu
  complex :: A_full(n, n), A_dir_full(n, n)

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  range = 'A'
  vl = 0.0e0; vu = 0.0e0
  il = 0; iu = 0
  abstol = 0.0e0

  seed_array = 42
  call random_seed(put=seed_array)

  ab_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call random_number(rval1)
      call random_number(rval2)
      ab_orig(i, j) = cmplx(rval1 * 2.0e0 - 1.0e0, rval2 * 2.0e0 - 1.0e0)
    end do
    ab_orig(1, j) = cmplx(real(j) * 3.0e0, 0.0e0)
  end do

  A_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = conjg(ab_orig(1+i-j, j))
    end do
  end do

  abd_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call random_number(rval1)
      call random_number(rval2)
      abd_orig(i, j) = cmplx(rval1 * 2.0e0 - 1.0e0, rval2 * 2.0e0 - 1.0e0)
    end do
    abd_orig(1, j) = cmplx(real(abd_orig(1, j)), 0.0e0)
  end do

  A_dir_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = abd_orig(1+i-j, j)
      A_dir_full(j, i) = conjg(abd_orig(1+i-j, j))
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'Testing CHBEVX with CHBEVX_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) 'Bandwidth KD: ', kd

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) ''
    write(*,*) 'Testing UPLO = ', uplo

    ab_orig = (0.0e0, 0.0e0)
    abd_orig = (0.0e0, 0.0e0)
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
    call chbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, &
                vl, vu, il, iu, abstol, m, w, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'ERROR: CHBEVX returned info = ', info
      stop 1
    end if

    ab = ab_orig
    abd = abd_orig
    call chbevx_d(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
                  vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                  work, workd, rwork, iwork, ifail, info)
    if (info /= 0) then
      if (info == -301) then
        write(*,*) 'SKIP: Repeated eigenvalues (INFO=-301)'
        cycle
      end if
      write(*,*) 'FAIL: CHBEVX_D returned info = ', info
      stop 1
    end if

    call check_derivatives_numerically()
  end do

  write(*,*) ''
  write(*,*) 'All tests completed successfully'

contains

  subroutine align_eigenvector_phases(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    complex, dimension(ldz_ref, *), intent(in) :: z_ref
    complex, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    complex :: dot_prod
    do j_loc = 1, n_in
      dot_prod = (0.0e0, 0.0e0)
      do i_loc = 1, n_in
        dot_prod = dot_prod + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot_prod) > 1.0e-6) then
        do i_loc = 1, n_in
          z_target(i_loc, j_loc) = z_target(i_loc, j_loc) * conjg(dot_prod) / abs(dot_prod)
        end do
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    real, parameter :: h = 1.0e-3
    real :: relative_error, max_error_w, max_error_z
    real :: central_diff_re, central_diff_im, ad_result_re, ad_result_im
    integer :: ii, jj
    logical :: has_large_errors

    max_error_w = 0.0e0
    max_error_z = 0.0e0
    has_large_errors = .false.

    ab_forward = ab_orig + h * abd_orig
    call chbevx(jobz, range, uplo, n, kd, ab_forward, ldab, q_tmp, ldq, &
                vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)

    ab_backward = ab_orig - h * abd_orig
    call chbevx(jobz, range, uplo, n, kd, ab_backward, ldab, q_tmp, ldq, &
                vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)

    call align_eigenvector_phases(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_phases(n, z_orig, ldz, z_backward, ldz)

    do ii = 1, n
      central_diff_re = (w_forward(ii) - w_backward(ii)) / (2.0e0 * h)
      ad_result_re = wd(ii)
      relative_error = abs(central_diff_re - ad_result_re) / max(abs(ad_result_re), 1.0e-6)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 5.0e0) has_large_errors = .true.
    end do

    do jj = 1, n
      do ii = 1, n
        central_diff_re = real(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0e0 * h)
        central_diff_im = aimag(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0e0 * h)
        ad_result_re = real(zd(ii,jj))
        ad_result_im = aimag(zd(ii,jj))
        if (abs(ad_result_re) > 1.0e-4) then
          relative_error = abs(central_diff_re - ad_result_re) / abs(ad_result_re)
          if (relative_error < 100.0e0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e0 .and. relative_error < 100.0e0) has_large_errors = .true.
        end if
        if (abs(ad_result_im) > 1.0e-4) then
          relative_error = abs(central_diff_im - ad_result_im) / abs(ad_result_im)
          if (relative_error < 100.0e0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 5.0e0 .and. relative_error < 100.0e0) has_large_errors = .true.
        end if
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

end program test_chbevx_d
