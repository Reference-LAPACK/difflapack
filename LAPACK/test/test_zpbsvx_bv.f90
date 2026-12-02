! Vector reverse for ZPBSVX_BV.
program test_zpbsvx_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_zpbsvx
  implicit none

  integer, parameter :: n = 10, kd = 2, nrhs = 2, ndir = 3
  integer, parameter :: ldab = kd + 1, ldafb = ldab, ldx = n, ldb = n
  double precision, parameter :: h = 1.0d-6, fail_tol = 2.0d-2
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double complex :: ab_temp(ldab, n)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, jj, ii, kr, idir
  integer :: iseed(4)
  logical :: strict_ok, suite_ok
  double precision :: rr(1), ri(1), err_a, err_b, max_err_ab, max_err_fd
  double precision :: vjp_ad, vjp_fd, j_p, j_m, abs_error, abs_reference, relative_error
  complex*16 :: ab(ldab, n), afb(ldafb, n), b(ldb, nrhs), x(ldx, nrhs)
  complex*16 :: ab_orig(ldab, n), b_orig(ldb, nrhs)
  complex*16 :: adb_bv(ndir, ldafb, n), adb_ref(ldafb, n), bdb(ndir, ldb, nrhs), b_wrk(ldb, nrhs)
  complex*16 :: x_bar(ndir, ldb, nrhs), ab_dir(ldab, n), b_dir(ldb, nrhs)
  complex*16 :: ab_p(ldab, n), ab_m(ldab, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  double precision :: s(n), rwork(n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: work(3 * n)
  complex*16 :: afb_w(ldafb, n), x_fd(ldx, nrhs)
  character(len=1) :: equed

  external :: zpbsvx, zpbsvx_b, zpbsvx_bv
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

    suite_ok = .true.
    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1365, MOD(2297+(42 + strict_try - 1)*7, 4096), MOD(3354+(42 + strict_try - 1)*13, 4096), 2*MOD(299+(42 + strict_try - 1)*19, 2048)+1/)
      ab_orig = (0.0d0, 0.0d0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          kr = 1 + ii - jj
          if (ii == jj) then
            call dlarnv(1, iseed, 1, rr)
            ab_orig(kr, jj) = cmplx(5.0d0 * dble(n) + rr(1) * 0.1d0, 0.0d0, 8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            ab_orig(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.2d0, (ri(1) * 2.0d0 - 1.0d0) * 0.2d0, 8)
          end if
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
      do idir = 1, ndir
        do j = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            x_bar(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
          end do
        end do
      end do
    ! Convert banded storage from L to U format if needed
    if (uplo == 'U') then
      ab_temp = ab_orig
      ab_orig = (0.0d0,0.0d0)
      do j = 1, n
        do i = max(1, j - kd), j
          ab_orig(kd + 1 + i - j, j) = dconjg(ab_temp(1 + j - i, i))
        end do
      end do
    end if

      strict_ok = lapack_strict_check_zpbsvx(uplo, n, kd, ab_orig, ldab)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ab = ab_orig
    afb = (0.0d0, 0.0d0)
    b = b_orig
    equed = 'N'
    call zpbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call zpbsvx_bv(uplo, n, kd, nrhs, afb, adb_bv, ldafb, x, bdb, ldx, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err_ab = 0.0d0
    do idir = 1, ndir
      b_wrk(:, :) = x_bar(idir, :, :)
      call zpbsvx_b(uplo, n, kd, nrhs, afb, adb_ref, ldafb, x, b_wrk, ldx, ldb, info)
      if (info /= 0) stop 1
      err_a = 0.0d0
      do j = 1, n
        do i = 1, ldab
          err_a = max(err_a, abs(adb_bv(idir, i, j) - adb_ref(i, j)))
        end do
      end do
      err_b = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          err_b = max(err_b, abs(bdb(idir, i, j) - b_wrk(i, j)))
        end do
      end do
      max_err_ab = max(max_err_ab, err_a, err_b)
    end do
    if (max_err_ab > fail_tol) suite_ok = .false.

    max_err_fd = 0.0d0
    do idir = 1, ndir
      ab_dir = (0.0d0, 0.0d0)
      do jj = 1, n
        do ii = jj, min(n, jj + kd)
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          kr = 1 + ii - jj
          ab_dir(kr, jj) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.06d0, (ri(1) * 2.0d0 - 1.0d0) * 0.06d0, 8)
        end do
      end do
      ! Convert ab_dir from L to U format if needed
      if (uplo == 'U') then
        ab_temp = ab_dir
        ab_dir = (0.0d0, 0.0d0)
        do jj = 1, n
          do ii = max(1, jj - kd), jj
            ab_dir(kd + 1 + ii - jj, jj) = dconjg(ab_temp(1 + jj - ii, ii))
          end do
        end do
      end if
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do

      b_wrk(:, :) = x_bar(idir, :, :)
      call zpbsvx_b(uplo, n, kd, nrhs, afb, adb_ref, ldafb, x, b_wrk, ldx, ldb, info)
      if (info /= 0) stop 0
      bdb(idir, :, :) = b_wrk(:, :)

      vjp_ad = 0.0d0
      do j = 1, n
        do i = 1, ldab
          vjp_ad = vjp_ad + dble(real(dconjg(adb_ref(i, j)) * ab_dir(i, j)))
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          vjp_ad = vjp_ad + dble(real(dconjg(bdb(idir, i, j)) * b_dir(i, j)))
        end do
      end do

      ab_p = ab_orig + h * ab_dir
      b_p = b_orig + h * b_dir
      afb_w = (0.0d0, 0.0d0)
      equed = 'N'
      call zpbsvx(fact, uplo, n, kd, nrhs, ab_p, ldab, afb_w, ldafb, equed, s, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, &
          rwork, info_fd)
      if (info_fd /= 0) stop 0
      j_p = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_p = j_p + dble(real(dconjg(x_fd(i, j)) * x_bar(idir, i, j)))
        end do
      end do
      ab_m = ab_orig - h * ab_dir
      b_m = b_orig - h * b_dir
      afb_w = (0.0d0, 0.0d0)
      equed = 'N'
      call zpbsvx(fact, uplo, n, kd, nrhs, ab_m, ldab, afb_w, ldafb, equed, s, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, &
          rwork, info_fd)
      if (info_fd /= 0) stop 0
      j_m = 0.0d0
      do j = 1, nrhs
        do i = 1, n
          j_m = j_m + dble(real(dconjg(x_fd(i, j)) * x_bar(idir, i, j)))
        end do
      end do
      vjp_fd = (j_p - j_m) / (2.0d0 * h)
      abs_error = abs(vjp_fd - vjp_ad)
      abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      relative_error = abs_error / abs_reference
      max_err_fd = max(max_err_fd, relative_error)
    end do
    if (max_err_fd > fail_tol) suite_ok = .false.

    if (.not. suite_ok) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max |BV - scalar| err: ', max_err_ab
  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', max_err_fd

end program test_zpbsvx_bv
