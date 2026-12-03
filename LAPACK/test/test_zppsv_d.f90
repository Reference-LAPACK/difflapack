! Test ZPPSV_D vs central FD (Hermitian SPD packed, UPLO='L').
program test_zppsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zppsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: npack = n*(n + 1)/2
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk
  integer :: iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: ap(npack), dap(npack)
  complex*16 :: ap_orig(npack), dap_orig(npack)
  complex*16 :: b(ldb, nrhs), bd(ldb, nrhs)
  complex*16 :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  complex*16 :: ap_plus(npack), ap_minus(npack)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: max_err, rel_err

  external :: zppsv, zppsv_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3196, MOD(1788+(42 + strict_try - 1)*7, 4096), MOD(102+(42 + strict_try - 1)*13, 4096), 2*MOD(714+(42 + strict_try - 1)*19, 2048)+1/)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            call dlarnv(1, iseed, 1, rr)
            ap_orig(kk) = cmplx(5.0d0 * dble(n) + rr(1), 0.0d0, 8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            ap_orig(kk) = cmplx((rr(1)*2.0d0 - 1.0d0)*0.25d0, (ri(1)*2.0d0 - 1.0d0)*0.25d0, 8)
          end if
        end do
      end do

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          if (i == j) then
            dap_orig(kk) = cmplx((rr(1)*2.0d0 - 1.0d0)*0.08d0, 0.0d0, 8)
          else
            dap_orig(kk) = cmplx((rr(1)*2.0d0 - 1.0d0)*0.08d0, (ri(1)*2.0d0 - 1.0d0)*0.08d0, 8)
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1)*2.0d0 - 1.0d0, ri(1)*2.0d0 - 1.0d0, 8)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          bd_orig(i, j) = cmplx(rr(1)*2.0d0 - 1.0d0, ri(1)*2.0d0 - 1.0d0, 8)
        end do
      end do

      strict_ok = lapack_strict_check_zppsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    b = b_orig
    dap = dap_orig
    bd = bd_orig
    call zppsv_d(uplo, n, nrhs, ap, dap, b, bd, ldb, info)
    if (info /= 0) stop 1

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        ap_plus = ap_orig + h*dap_orig
        b_plus = b_orig + h*bd_orig
        call zppsv(uplo, n, nrhs, ap_plus, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        ap_minus = ap_orig - h*dap_orig
        b_minus = b_orig - h*bd_orig
        call zppsv(uplo, n, nrhs, ap_minus, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        x_plus = b_plus
        x_minus = b_minus
        central_diff = (x_plus(i, j) - x_minus(i, j))/(2.0d0*h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j))/abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) stop 1
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zppsv_d

