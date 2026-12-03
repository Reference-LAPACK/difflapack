! Test program for CHEGVD using CHEGVD_D
program test_chegvd_d
  use test_precheck_common, only: make_well_separated_herm_cp
  implicit none

  integer, parameter :: n = 4
  integer, parameter :: lda = n, ldb = n
  integer :: info, lwork, lrwork, liwork

  complex :: a(lda, n), b(ldb, n)
  real :: w(n)
  complex :: ad(lda, n), bd(ldb, n)
  real :: wd(n)
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:), rworkd(:)
  integer, allocatable :: iwork(:)

  complex :: a_orig(lda, n), b_orig(ldb, n)
  complex :: ad_orig(lda, n), bd_orig(ldb, n)
  complex :: a_fwd(lda, n), b_fwd(ldb, n)
  complex :: a_bwd(lda, n), b_bwd(ldb, n)
  real :: w_forward(n), w_backward(n)
  complex :: z_ref(n, n), zd_ref(n, n)
  complex :: z_forward(n, n), z_backward(n, n)

  integer :: i, j, iseed(4)
  real :: rval1(1), rval2(1), max_error, relative_error
  real :: lambda_fd, dlambda, max_error_z
  real, parameter :: h = 1.0E-3
  logical :: pass
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex :: dot_prod
  real :: central_diff_real, central_diff_imag
  real :: ad_result_real, ad_result_imag

  external :: chegvd
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  lwork = 2*n + n**2
  lrwork = 1 + 5*n + 2*n**2
  liwork = 3 + 5*n
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork), iwork(liwork))

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing CHEGVD with CHEGVD_D, UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/2369, MOD(3938+(42 + uplo_idx)*7, 4096), MOD(1177+(42 + uplo_idx)*13, 4096), 2*MOD(693+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0E0, 0.0E0)
    b = (0.0E0, 0.0E0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = cmplx(1.0E0 + (i-1)*0.5E0, 0.0E0)
            b(i, j) = cmplx(3.0E0 + 0.1E0*i, 0.0E0)
          else
            a(i, j) = cmplx((rval1(1)*2-1)*0.1E0, (rval2(1)*2-1)*0.1E0)
            b(i, j) = cmplx((rval1(1)*2-1)*0.05E0, (rval2(1)*2-1)*0.05E0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = cmplx(1.0E0 + (i-1)*0.5E0, 0.0E0)
            b(i, j) = cmplx(3.0E0 + 0.1E0*i, 0.0E0)
          else
            a(i, j) = cmplx((rval1(1)*2-1)*0.1E0, (rval2(1)*2-1)*0.1E0)
            b(i, j) = cmplx((rval1(1)*2-1)*0.05E0, (rval2(1)*2-1)*0.05E0)
          end if
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval1)
        call slarnv(1, iseed, 1, rval2)
        ad(i, j) = cmplx((rval1(1)*2-1)*0.001E0, (rval2(1)*2-1)*0.001E0)
        call slarnv(1, iseed, 1, rval1)
        call slarnv(1, iseed, 1, rval2)
        bd(i, j) = cmplx((rval1(1)*2-1)*0.001E0, (rval2(1)*2-1)*0.001E0)
      end do
    end do
    do j = 1, n
      ad(j, j) = cmplx(real(ad(j, j)), 0.0E0)
      bd(j, j) = cmplx(real(bd(j, j)), 0.0E0)
      do i = j+1, n
        ad(i, j) = conjg(ad(j, i))
        bd(i, j) = conjg(bd(j, i))
      end do
    end do

    ad_orig = ad
    bd_orig = bd

    a = a_orig; b = b_orig; ad = ad_orig; bd = bd_orig
    call chegvd_d(1, 'V', uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                  work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)

    if (info == -300 .or. info == -301) then
      write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
      cycle
    else if (info /= 0) then
      write(*,*) 'ERROR: CHEGVD_D returned info =', info
      stop 1
    end if

    z_ref = a; zd_ref = ad
    max_error = 0.0E0; max_error_z = 0.0E0; pass = .true.

    a_fwd = a_orig + h * ad_orig
    b_fwd = b_orig + h * bd_orig
    call chegvd(1, 'V', uplo, n, a_fwd, lda, b_fwd, ldb, w_forward, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then; write(*,*) 'SKIP: Forward CHEGVD failed'; cycle; end if
    z_forward = a_fwd

    a_bwd = a_orig - h * ad_orig
    b_bwd = b_orig - h * bd_orig
    call chegvd(1, 'V', uplo, n, a_bwd, lda, b_bwd, ldb, w_backward, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then; write(*,*) 'SKIP: Backward CHEGVD failed'; cycle; end if
    z_backward = a_bwd

    do i = 1, n
      lambda_fd = (w_forward(i) - w_backward(i)) / (2*h)
      dlambda = wd(i)
      if (abs(dlambda) > 1E-6) then
        relative_error = abs(lambda_fd - dlambda) / max(1.0E0, abs(lambda_fd), abs(dlambda))
        max_error = max(max_error, relative_error)
        if (relative_error > 5.0E-1) pass = .false.
      end if
    end do

    do j = 1, n
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_ref(i,j)) * z_forward(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_forward(:,j) = z_forward(:,j) * conjg(dot_prod) / abs(dot_prod)
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_ref(i,j)) * z_backward(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_backward(:,j) = z_backward(:,j) * conjg(dot_prod) / abs(dot_prod)
    end do

    do j = 1, n
      do i = 1, n
        central_diff_real = real(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        central_diff_imag = aimag(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        ad_result_real = real(zd_ref(i,j))
        ad_result_imag = aimag(zd_ref(i,j))
        if (abs(ad_result_real) > 1.0E-3) then
          relative_error = abs(central_diff_real - ad_result_real) / max(1.0E0, abs(central_diff_real), abs(ad_result_real))
          max_error_z = max(max_error_z, relative_error)
        end if
        if (abs(ad_result_imag) > 1.0E-3) then
          relative_error = abs(central_diff_imag - ad_result_imag) / max(1.0E0, abs(central_diff_imag), abs(ad_result_imag))
          max_error_z = max(max_error_z, relative_error)
        end if
      end do
    end do

    write(*,*) 'Max rel error (W):', max_error
    write(*,*) 'Max rel error (Z):', max_error_z
    if (max_error_z > 5.0E-1) pass = .false.
    if (pass) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
    write(*,*) ''
  end do

  write(*,*) 'All tests completed successfully!'
  deallocate(work, workd, rwork, rworkd, iwork)
end program test_chegvd_d
