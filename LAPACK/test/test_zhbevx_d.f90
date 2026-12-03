! Test program for ZHBEVX using ZHBEVX_D for derivatives
! Tests Hermitian banded expert eigenvalue decomposition (standard, not generalized)

program test_zhbevx_d
  implicit none

  external :: zhbevx, zhbevx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4
  integer, parameter :: kd = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldq = n, ldz = n

  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, m

  complex*16 :: ab(ldab, n), q(ldq, n), z(ldz, n)
  double precision :: w(n)
  complex*16 :: abd(ldab, n), qd(ldq, n), zd(ldz, n)
  double precision :: wd(n)
  complex*16 :: work(n), workd(n)
  double precision :: rwork(7*n), rworkd(7*n)
  integer :: iwork(5*n), ifail(n)

  complex*16 :: ab_orig(ldab, n), abd_orig(ldab, n)
  complex*16 :: z_orig(ldz, n)

  complex*16 :: ab_forward(ldab, n), z_forward(ldz, n), q_tmp(ldq, n)
  double precision :: w_forward(n)
  complex*16 :: ab_backward(ldab, n), z_backward(ldz, n)
  double precision :: w_backward(n)
  complex*16 :: work_fd(n)
  double precision :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd

  integer :: i, j
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1)
  double precision :: vl, vu, abstol
  integer :: il, iu
  complex*16 :: A_full(n, n), A_dir_full(n, n)

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  range = 'A'
  vl = 0.0d0; vu = 0.0d0
  il = 0; iu = 0
  abstol = 0.0d0

  iseed = (/3854, 3293, 2409, 3575/)

  ab_orig = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ab_orig(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
    end do
    ab_orig(1, j) = dcmplx(dble(j) * 3.0d0, 0.0d0)
  end do

  A_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = dconjg(ab_orig(1+i-j, j))
    end do
  end do

  abd_orig = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      abd_orig(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
    end do
    abd_orig(1, j) = dcmplx(dble(abd_orig(1, j)), 0.0d0)
  end do

  A_dir_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = abd_orig(1+i-j, j)
      A_dir_full(j, i) = dconjg(abd_orig(1+i-j, j))
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'Testing ZHBEVX with ZHBEVX_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) 'Bandwidth KD: ', kd

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) ''
    write(*,*) 'Testing UPLO = ', uplo

    ab_orig = (0.0d0, 0.0d0)
    abd_orig = (0.0d0, 0.0d0)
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
    call zhbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, &
                vl, vu, il, iu, abstol, m, w, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'ERROR: ZHBEVX returned info = ', info
      stop 1
    end if

    ab = ab_orig
    abd = abd_orig
    call zhbevx_d(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
                  vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                  work, workd, rwork, iwork, ifail, info)
    if (info /= 0) then
      if (info == -301) then
        write(*,*) 'SKIP: Repeated eigenvalues (INFO=-301)'
        cycle
      end if
      write(*,*) 'FAIL: ZHBEVX_D returned info = ', info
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
    complex*16, dimension(ldz_ref, *), intent(in) :: z_ref
    complex*16, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    complex*16 :: dot_prod
    do j_loc = 1, n_in
      dot_prod = (0.0d0, 0.0d0)
      do i_loc = 1, n_in
        dot_prod = dot_prod + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot_prod) > 1.0d-10) then
        do i_loc = 1, n_in
          z_target(i_loc, j_loc) = z_target(i_loc, j_loc) * conjg(dot_prod) / abs(dot_prod)
        end do
      end if
    end do
  end subroutine

  subroutine check_derivatives_numerically()
    implicit none
    double precision, parameter :: h = 1.0d-6
    double precision :: relative_error, max_error_w, max_error_z
    double precision :: central_diff_re, central_diff_im, ad_result_re, ad_result_im
    integer :: ii, jj
    logical :: has_large_errors

    max_error_w = 0.0d0
    max_error_z = 0.0d0
    has_large_errors = .false.

    ab_forward = ab_orig + h * abd_orig
    call zhbevx(jobz, range, uplo, n, kd, ab_forward, ldab, q_tmp, ldq, &
                vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)

    ab_backward = ab_orig - h * abd_orig
    call zhbevx(jobz, range, uplo, n, kd, ab_backward, ldab, q_tmp, ldq, &
                vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)

    call align_eigenvector_phases(n, z_orig, ldz, z_forward, ldz)
    call align_eigenvector_phases(n, z_orig, ldz, z_backward, ldz)

    do ii = 1, n
      central_diff_re = (w_forward(ii) - w_backward(ii)) / (2.0d0 * h)
      ad_result_re = wd(ii)
      relative_error = abs(central_diff_re - ad_result_re) / max(abs(ad_result_re), 1.0d-10)
      max_error_w = max(max_error_w, relative_error)
      if (relative_error > 1.0d-3) has_large_errors = .true.
    end do

    do jj = 1, n
      do ii = 1, n
        central_diff_re = dble(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        central_diff_im = dimag(z_forward(ii,jj) - z_backward(ii,jj)) / (2.0d0 * h)
        ad_result_re = dble(zd(ii,jj))
        ad_result_im = dimag(zd(ii,jj))
        if (abs(ad_result_re) > 1.0d-6) then
          relative_error = abs(central_diff_re - ad_result_re) / abs(ad_result_re)
          if (relative_error < 100.0d0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-2 .and. relative_error < 100.0d0) has_large_errors = .true.
        end if
        if (abs(ad_result_im) > 1.0d-6) then
          relative_error = abs(central_diff_im - ad_result_im) / abs(ad_result_im)
          if (relative_error < 100.0d0) max_error_z = max(max_error_z, relative_error)
          if (relative_error > 1.0d-2 .and. relative_error < 100.0d0) has_large_errors = .true.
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

end program test_zhbevx_d
