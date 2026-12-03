! Reverse test for ZPOSVX_B; J = Re sum conjg(X)*Xbar.
program test_zposvx_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zposvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j
  integer :: iseed(4)
  logical :: strict_ok
  double precision :: rr(1), ri(1), vjp_ad, vjp_fd, j_p, j_m, rel_err
  complex*16 :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  complex*16 :: adb(lda, n), bdb(ldb, nrhs), x_bar(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: a_dir(lda, n), b_dir(ldb, nrhs)
  complex*16 :: a_p(lda, n), a_m(lda, n), b_p(ldb, nrhs), b_m(ldb, nrhs)
  double precision :: s(n), rwork(2 * n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: work(3 * n)
  complex*16 :: af_w(ldaf, n), x_fd(ldx, nrhs)
  character(len=1) :: equed

  external :: zposvx, zposvx_b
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
      iseed = (/3069, MOD(3884+(42 + strict_try - 1)*7, 4096), MOD(2099+(42 + strict_try - 1)*13, 4096), 2*MOD(487+(42 + strict_try - 1)*19, 2048)+1/)
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call dlarnv(1, iseed, 1, rr)
            a_orig(i, j) = cmplx(dble(n) + rr(1), 0.0d0, 8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            a_orig(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.3d0, (ri(1) * 2.0d0 - 1.0d0) * 0.3d0, 8)
          end if
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_orig(i, j) = dconjg(a_orig(j, i))
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_orig(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call dlarnv(1, iseed, 1, rr)
            a_dir(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.1d0, 0.0d0, 8)
          else
            call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
            a_dir(i, j) = cmplx((rr(1) * 2.0d0 - 1.0d0) * 0.1d0, (ri(1) * 2.0d0 - 1.0d0) * 0.1d0, 8)
          end if
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir(i, j) = dconjg(a_dir(j, i))
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          b_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rr); call dlarnv(1, iseed, 1, ri)
          x_bar(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
      strict_ok = lapack_strict_check_zposvx(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    af = (0.0d0, 0.0d0)
    b = b_orig
    equed = 'N'
    call zposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
    if (info /= 0) stop 0

    bdb = x_bar
    call zposvx_b(uplo, n, nrhs, af, adb, ldaf, x, bdb, ldx, ldb, info)
    if (info /= 0) stop 0

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + dble(real(dconjg(adb(i, j)) * a_dir(i, j)))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        vjp_ad = vjp_ad + dble(real(dconjg(bdb(i, j)) * b_dir(i, j)))
      end do
    end do

    a_p = a_orig + h * a_dir
    b_p = b_orig + h * b_dir
    af_w = (0.0d0, 0.0d0)
    equed = 'N'
    call zposvx(fact, uplo, n, nrhs, a_p, lda, af_w, ldaf, equed, s, b_p, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_p = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_p = j_p + dble(real(dconjg(x_fd(i, j)) * x_bar(i, j)))
      end do
    end do

    a_m = a_orig - h * a_dir
    b_m = b_orig - h * b_dir
    af_w = (0.0d0, 0.0d0)
    equed = 'N'
    call zposvx(fact, uplo, n, nrhs, a_m, lda, af_w, ldaf, equed, s, b_m, ldb, x_fd, ldx, rcond, ferr, berr, work, rwork, info_fd)
    if (info_fd /= 0) stop 0
    j_m = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        j_m = j_m + dble(real(dconjg(x_fd(i, j)) * x_bar(i, j)))
      end do
    end do

    vjp_fd = (j_p - j_m) / (2.0d0 * h)
    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    write (*, '(1x,a,es12.4)') 'Rel err VJP: ', rel_err
    if (rel_err > 1.0d-3) stop 1
    write (*, '(1x,a)') 'PASS.'
  end do  ! uplo loop

end program test_zposvx_b
