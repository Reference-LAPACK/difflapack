! Scalar reverse-mode test for ZPBSV_B (Hermitian SPD band).
program test_zpbsv_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zpbsv
  implicit none

  external :: zpbsv, zpbtrf, zpbtrs, zpbsv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, kd = 2, nrhs = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-4
  double precision, parameter :: fail_tol = 2.5d-3
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex*16 :: ab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, ir, jj, ii, kr
  integer :: iseed(4)
  double precision :: rr(1), ri(1)

  complex*16 :: ab(ldab, n), b(ldb, nrhs)
  complex*16 :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex*16 :: adb(ldab, n), bdb(ldb, nrhs)
  complex*16 :: x_bar(ldb, nrhs)
  complex*16 :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)

  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/3646, MOD(2554+(42 + strict_try - 1)*7, 4096), MOD(1452+(42 + strict_try - 1)*13, 4096), 2*MOD(1046+(42 + strict_try - 1)*19, 2048)+1/)

      ab_orig = (0.0d0, 0.0d0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_orig(kr, jj) = cmplx(5.0d0 * real(n),  0.0d0,  8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            ab_orig(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.2d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.2d0,  8)
          end if
        end do
      end do

      ab_dir = (0.0d0, 0.0d0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          kr = 1 + ii - jj
          if (ii == jj) then
            ab_dir(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.06d0,  0.0d0,  8)
          else
            ab_dir(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.06d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.06d0,  8)
          end if
        end do
      end do
      ! Convert ab_dir from L to U format if needed
      if (uplo == 'U') then
        ab_temp = ab_dir
        ab_dir = (0.0d0, 0.0d0)
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            ab_dir(kd + 1 + ii - jj, jj) = conjg(ab_temp(1 + jj - ii, ii))
          end do
        end do
      end if

      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_orig(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_dir(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          x_bar(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
        end do
      end do

    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = (0.0d0,0.0d0)
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          ab_orig(kd + 1 + ii - jj, jj) = conjg(ab_temp(1 + jj - ii, ii))
        end do
      end do
    end if

      strict_ok = lapack_strict_check_zpbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ab = ab_orig
    b = b_orig
    call zpbtrf(uplo, n, kd, ab, ldab, info)
    if (info /= 0) stop 0
    call zpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call zpbsv_b(uplo, n, kd, nrhs, ab, adb, ldab, b, bdb, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0d0
    do jj = 1, n
      do ii = 1, ldab
        vjp_ad = vjp_ad + real(real(conjg(adb(ii, jj)) * ab_dir(ii, jj)))
      end do
    end do
    do ir = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(i, ir)) * b_dir(i, ir)))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    b_plus = b_orig + h * b_dir
    call zpbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_plus = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        j_plus = j_plus + real(real(conjg(b_plus(i, ir)) * x_bar(i, ir)))
      end do
    end do

    ab_minus = ab_orig - h * ab_dir
    b_minus = b_orig - h * b_dir
    call zpbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
    if (info_fd /= 0) stop 0
    j_minus = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        j_minus = j_minus + real(real(conjg(b_minus(i, ir)) * x_bar(i, ir)))
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    has_large_errors = relative_error > fail_tol
    if (has_large_errors) stop 1
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

end program test_zpbsv_b
