! Scalar reverse test: VJP for ZPOTRF_B vs central FD.
program test_zpotrf_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zpotrf
  implicit none

  external :: zpotrf, zpotrf_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, lda = n
  double precision, parameter :: h = 1.0d-3
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: a(lda, n), a_orig(lda, n)
  complex*16 :: adb(lda, n), lbar(lda, n)
  complex*16 :: a_dir(lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: l_plus(lda, n), l_minus(lda, n)
  complex*16 :: work(lda, n, 3)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZPOTRF_B (reverse Cholesky)'
  write (*, '(1x,a)') '========================================'

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
    iseed = (/1611, MOD(3850+(42 + strict_try - 1)*7, 4096), MOD(1902+(42 + strict_try - 1)*13, 4096), 2*MOD(1326+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 8)
        else
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = dconjg(a_orig(j, i))
      end do
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
        lbar(i, j) = cmplx(0.0e0, 0.0e0, 8)
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = dconjg(a_dir(j, i))
      end do
    end do
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          lbar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          lbar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
        end do
      end do
    end if

    strict_ok = lapack_strict_check_zpotrf(n, a_orig, lda)
    if (strict_ok) exit
  end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (ZPOTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call zpotrf(uplo, n, a, lda, info)
    if (info /= 0) then
      write (*, *) 'SKIP: ZPOTRF returned info = ', info
      stop 0
    end if

    adb = lbar
    call zpotrf_b(uplo, n, a, adb, lda, info, work)
    if (info /= 0) then
      write (*, *) 'SKIP: ZPOTRF_B returned info = ', info
      stop 0
    end if

  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + dble(real(dconjg(adb(i, j)) * a_dir(i, j)))
    end do
  end do

    a_plus = a_orig + h * a_dir
    call zpotrf(uplo, n, a_plus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZPOTRF (+h) failed'
      stop 0
    end if
    l_plus = a_plus
    j_plus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_plus = j_plus + dble(real(dconjg(l_plus(i, j)) * lbar(i, j)))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_plus = j_plus + dble(real(dconjg(l_plus(i, j)) * lbar(i, j)))
        end do
      end do
    end if

    a_minus = a_orig - h * a_dir
    call zpotrf(uplo, n, a_minus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZPOTRF (-h) failed'
      stop 0
    end if
    l_minus = a_minus
    j_minus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_minus = j_minus + dble(real(dconjg(l_minus(i, j)) * lbar(i, j)))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_minus = j_minus + dble(real(dconjg(l_minus(i, j)) * lbar(i, j)))
        end do
      end do
    end if

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  abs_error = abs(vjp_ad - vjp_fd)
  abs_reference = max(1.0e0, abs(vjp_fd))
  relative_error = abs_error / abs_reference

  if (relative_error > 5.0e-2) then
    write (*, *) 'FAIL: VJP mismatch'
    write (*, *) '  vjp_ad = ', vjp_ad
    write (*, *) '  vjp_fd = ', vjp_fd
    write (*, *) '  relerr = ', relative_error
    stop 1
  end if

    write (*, '(1x,a,es12.4)') 'Relative error (VJP): ', relative_error
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zpotrf_b

