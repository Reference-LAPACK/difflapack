! Test ZPBSV_D vs central FD (Hermitian SPD band, UPLO='L').
program test_zpbsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zpbsv
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2
  integer, parameter :: ldab = kd + 1
  integer, parameter :: ldb = n
  double precision, parameter :: h = 1.0d-4
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex*16 :: ab_temp(ldab, n)
  complex*16 :: dab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, ir, jj, ii, kr
  integer :: iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: ab(ldab, n), dab(ldab, n)
  complex*16 :: ab_orig(ldab, n), dab_orig(ldab, n)
  complex*16 :: b(ldb, nrhs), bd(ldb, nrhs)
  complex*16 :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: max_err, rel_err

  external :: zpbsv, zpbsv_d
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
      iseed = (/3644, MOD(962+(42 + strict_try - 1)*7, 4096), MOD(2999+(42 + strict_try - 1)*13, 4096), 2*MOD(1295+(42 + strict_try - 1)*19, 2048)+1/)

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

      dab_orig = (0.0d0, 0.0d0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          kr = 1 + ii - jj
          if (ii == jj) then
            dab_orig(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.06d0,  0.0d0,  8)
          else
            dab_orig(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.06d0,  (ri(1) * 2.0d0 - 1.0d0) * 0.06d0,  8)
          end if
        end do
      end do

      do ir = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_orig(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          bd_orig(i, ir) = cmplx(rr(1) * 2.0d0 - 1.0d0,  ri(1) * 2.0d0 - 1.0d0,  8)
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
      dab_temp = dab_orig
      dab_orig = (0.0d0,0.0d0)
      do jj = 1, n
        do ii = max(1, jj - kd), jj
          dab_orig(kd + 1 + ii - jj, jj) = dab_temp(1 + jj - ii, ii)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_zpbsv(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ab = ab_orig
    b = b_orig
    dab = dab_orig
    bd = bd_orig
    call zpbsv_d(uplo, n, kd, nrhs, ab, dab, ldab, b, bd, ldb, info)
    if (info /= 0) stop 1

    max_err = 0.0d0
    do ir = 1, nrhs
      do i = 1, n
        ab_plus = ab_orig + h * dab_orig
        b_plus = b_orig + h * bd_orig
        call zpbsv(uplo, n, kd, nrhs, ab_plus, ldab, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        ab_minus = ab_orig - h * dab_orig
        b_minus = b_orig - h * bd_orig
        call zpbsv(uplo, n, kd, nrhs, ab_minus, ldab, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        x_plus = b_plus
        x_minus = b_minus
        central_diff = (x_plus(i, ir) - x_minus(i, ir)) / (2.0d0 * h)
        if (abs(bd(i, ir)) > 1.0d-6) then
          rel_err = abs(central_diff - bd(i, ir)) / abs(bd(i, ir))
        else
          rel_err = abs(central_diff - bd(i, ir))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0d-1) stop 1
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zpbsv_d

