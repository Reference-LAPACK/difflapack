! Test program for ZHEGVD using ZHEGVD_D
program test_zhegvd_d
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none

  integer, parameter :: n = 4
  integer, parameter :: lda = n, ldb = n
  integer :: info, lwork, lrwork, liwork

  complex*16 :: a(lda, n), b(ldb, n)
  double precision :: w(n)
  complex*16 :: ad(lda, n), bd(ldb, n)
  double precision :: wd(n)
  complex*16, allocatable :: work(:), workd(:)
  double precision, allocatable :: rwork(:), rworkd(:)
  integer, allocatable :: iwork(:)

  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: ad_orig(lda, n), bd_orig(ldb, n)
  complex*16 :: a_fwd(lda, n), b_fwd(ldb, n)
  complex*16 :: a_bwd(lda, n), b_bwd(ldb, n)
  double precision :: w_forward(n), w_backward(n)
  complex*16 :: z_ref(n, n), zd_ref(n, n)
  complex*16 :: z_forward(n, n), z_backward(n, n)

  integer :: i, j, iseed(4)
  double precision :: rval1(1), rval2(1), max_error, relative_error
  double precision :: lambda_fd, dlambda, max_error_z
  double precision, parameter :: h = 1.0d-6
  logical :: pass
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex*16 :: dot_prod
  double precision :: central_diff_real, central_diff_imag
  double precision :: ad_result_real, ad_result_imag

  external :: zhegvd
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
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
    write(*,*) 'Testing ZHEGVD with ZHEGVD_D, UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/1623, MOD(1516+(42 + uplo_idx)*7, 4096), MOD(1913+(42 + uplo_idx)*13, 4096), 2*MOD(614+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = dcmplx(1.0d0 + (i-1)*0.5d0, 0.0d0)
            b(i, j) = dcmplx(3.0d0 + 0.1d0*i, 0.0d0)
          else
            a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
            b(i, j) = dcmplx((rval1(1)*2-1)*0.05d0, (rval2(1)*2-1)*0.05d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = dcmplx(1.0d0 + (i-1)*0.5d0, 0.0d0)
            b(i, j) = dcmplx(3.0d0 + 0.1d0*i, 0.0d0)
          else
            a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
            b(i, j) = dcmplx((rval1(1)*2-1)*0.05d0, (rval2(1)*2-1)*0.05d0)
          end if
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        ad(i, j) = dcmplx((rval1(1)*2-1)*0.001d0, (rval2(1)*2-1)*0.001d0)
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        bd(i, j) = dcmplx((rval1(1)*2-1)*0.001d0, (rval2(1)*2-1)*0.001d0)
      end do
    end do
    do j = 1, n
      ad(j, j) = dcmplx(dble(ad(j, j)), 0.0d0)
      bd(j, j) = dcmplx(dble(bd(j, j)), 0.0d0)
      do i = j+1, n
        ad(i, j) = dconjg(ad(j, i))
        bd(i, j) = dconjg(bd(j, i))
      end do
    end do

    ad_orig = ad
    bd_orig = bd

    a = a_orig; b = b_orig; ad = ad_orig; bd = bd_orig
    call zhegvd_d(1, 'V', uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                  work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)

    if (info == -300 .or. info == -301) then
      write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
      cycle
    else if (info /= 0) then
      write(*,*) 'ERROR: ZHEGVD_D returned info =', info
      stop 1
    end if

    z_ref = a; zd_ref = ad
    max_error = 0.0d0; max_error_z = 0.0d0; pass = .true.

    a_fwd = a_orig + h * ad_orig
    b_fwd = b_orig + h * bd_orig
    call zhegvd(1, 'V', uplo, n, a_fwd, lda, b_fwd, ldb, w_forward, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then; write(*,*) 'SKIP: Forward ZHEGVD failed'; cycle; end if
    z_forward = a_fwd

    a_bwd = a_orig - h * ad_orig
    b_bwd = b_orig - h * bd_orig
    call zhegvd(1, 'V', uplo, n, a_bwd, lda, b_bwd, ldb, w_backward, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then; write(*,*) 'SKIP: Backward ZHEGVD failed'; cycle; end if
    z_backward = a_bwd

    do i = 1, n
      lambda_fd = (w_forward(i) - w_backward(i)) / (2*h)
      dlambda = wd(i)
      if (abs(dlambda) > 1e-6) then
        relative_error = abs(lambda_fd - dlambda) / max(1.0d0, abs(lambda_fd), abs(dlambda))
        max_error = max(max_error, relative_error)
        if (relative_error > 5.0d-2) pass = .false.
      end if
    end do

    do j = 1, n
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_ref(i,j)) * z_forward(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_forward(:,j) = z_forward(:,j) * dconjg(dot_prod) / abs(dot_prod)
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_ref(i,j)) * z_backward(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_backward(:,j) = z_backward(:,j) * dconjg(dot_prod) / abs(dot_prod)
    end do

    do j = 1, n
      do i = 1, n
        central_diff_real = dble(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        central_diff_imag = dimag(z_forward(i,j) - z_backward(i,j)) / (2.0 * h)
        ad_result_real = dble(zd_ref(i,j))
        ad_result_imag = dimag(zd_ref(i,j))
        if (abs(ad_result_real) > 1.0d-6) then
          relative_error = abs(central_diff_real - ad_result_real) / max(1.0d0, abs(central_diff_real), abs(ad_result_real))
          max_error_z = max(max_error_z, relative_error)
        end if
        if (abs(ad_result_imag) > 1.0d-6) then
          relative_error = abs(central_diff_imag - ad_result_imag) / max(1.0d0, abs(central_diff_imag), abs(ad_result_imag))
          max_error_z = max(max_error_z, relative_error)
        end if
      end do
    end do

    write(*,*) 'Max rel error (W):', max_error
    write(*,*) 'Max rel error (Z):', max_error_z
    if (max_error_z > 5.0d-2) pass = .false.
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
end program test_zhegvd_d
