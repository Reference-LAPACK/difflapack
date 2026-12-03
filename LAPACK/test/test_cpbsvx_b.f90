! Reverse test for CPBSVX_B; J = Re sum conjg(X)*Xbar.
program test_cpbsvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cpbsvx
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2
  integer, parameter :: ldab = kd + 1, ldafb = ldab, ldx = n, ldb = n
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  complex :: ab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, jj, ii, kr
  integer :: iseed(4)
  logical :: strict_ok
  real :: rr(1), ri(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  complex :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  complex :: adb(ldafb, n), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  complex :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex :: ab_dir(ldab, n), b_dir(ldb, nrhs)
  complex :: ab_p(ldab, n), ab_m(ldab, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  real :: s(n), rwork(n), ferr(nrhs), berr(nrhs), rcond
  complex :: work(3 * n)
  complex :: afb_w(ldafb, n), x_fd(ldx, nrhs)
  character(len=1) :: equed

  external :: cpbsvx, cpbsvx_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2186, MOD(1734+(42 + strict_try - 1)*7, 4096), MOD(1517+(42 + strict_try - 1)*13, 4096), 2*MOD(234+(42 + strict_try - 1)*19, 2048)+1/)
      ab_orig = (0.0e0, 0.0e0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            call slarnv(1, iseed, 1, rr)
            ab_orig(kr, jj) = cmplx(5.0e0 * real(n) + rr(1) * 0.1e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            ab_orig(kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.2e0, (ri(1) * 2.0e0 - 1.0e0) * 0.2e0, 4)
          end if
        end do
      end do
      ab_dir = (0.0e0, 0.0e0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          kr = 1 + ii - jj
          ab_dir(kr, jj) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.06e0, (ri(1) * 2.0e0 - 1.0e0) * 0.06e0, 4)
        end do
      end do
      ! Convert ab_dir from L to U format if needed
      if (uplo == 'U') then
        ab_temp = ab_dir
        ab_dir = (0.0e0, 0.0e0)
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            ab_dir(kd + 1 + ii - jj, jj) = conjg(ab_temp(1 + jj - ii, ii))
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          x_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = (0.0e0,0.0e0)
      do j = 1, n
        do i = max(1, j - kd), j
          ab_orig(kd + 1 + i - j, j) = conjg(ab_temp(1 + j - i, i))
        end do
      end do
    end if

      strict_ok = lapack_strict_check_cpbsvx(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ab = ab_orig
    afb = (0.0e0, 0.0e0)
    b = b_orig
    equed = 'N'
    call cpbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call cpbsvx_b(uplo, n, kd, nrhs, afb, adb, ldafb, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, ldab
        vjp_ad = vjp_ad + real(real(conjg(adb(i, j)) * ab_dir(i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + real(real(conjg(bdb(i, j)) * b_dir(i, j)))
      end do
    end do

    ab_p = ab_orig + h * ab_dir
    b_p = b_orig + h * b_dir
    afb_w = (0.0e0, 0.0e0)
    equed = 'N'
    call cpbsvx(fact, uplo, n, kd, nrhs, ab_p, ldab, afb_w, ldafb, equed, s, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, &
        rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_p = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_p = j_p + real(real(conjg(x_fd(i, j)) * x_bar(i, j)))
      end do
    end do

    ab_m = ab_orig - h * ab_dir
    b_m = b_orig - h * b_dir
    afb_w = (0.0e0, 0.0e0)
    equed = 'N'
    call cpbsvx(fact, uplo, n, kd, nrhs, ab_m, ldab, afb_w, ldafb, equed, s, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, &
        rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_m = 0.0e0
    do j = 1, nrhs
      do i = 1, n
        j_m = j_m + real(real(conjg(x_fd(i, j)) * x_bar(i, j)))
      end do
    end do

    vjp_fd = (j_p - j_m) / (2.0e0 * h)
    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
    if (rel_err > 2.0e-1) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_cpbsvx_b
