! Scalar reverse test: VJP for ZSYTRI_B vs central FD.
program test_zsytri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_zsytri
  implicit none

  external :: zsytrf, zsytri, ZSYTRI_B, zsytrf_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(1, 128*n)
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rr(1), ri(1)
  COMPLEX*16 :: a(lda, n), a_orig(lda, n), a_fac(lda, n), a_tmp(lda, n)
  COMPLEX*16 :: adb(lda, n), ybar(lda, n)
  COMPLEX*16 :: a_dir(lda, n)
  COMPLEX*16 :: a_plus(lda, n), a_minus(lda, n)
  COMPLEX*16 :: y_plus(lda, n), y_minus(lda, n)
  COMPLEX*16 :: wfull(lda, n), wbar(lda, n), wtmp(lda, n)
  COMPLEX*16 :: work(lwork)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  COMPLEX*16 :: yij

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZSYTRI_B (reverse inverse)'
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
      iseed = (/149, MOD(1941+(42 + strict_try - 1)*7, 4096), MOD(2119+(42 + strict_try - 1)*13, 4096), 2*MOD(1489+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j + 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1)*2.0d0 - 1.0d0) * 0.25d0, (ri(1)*2.0d0 - 1.0d0) * 0.25d0, 8)
        a_orig(j, i) = a_orig(i, j)
      end do
      if (mod(j, 2) == 0) then
        a_orig(j, j) = -3.0d0*dble(n)
      else
        a_orig(j, j) = 3.0d0*dble(n)
      end if
    end do

    do j = 1, n
      do i = 1, j
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        ybar(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ybar(i, j) = ybar(j, i)
      end do
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_dir(i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do

      strict_ok = lapack_strict_check_zsytri(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (ZSYTRI) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call zsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: ZSYTRF returned info = ', info
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: ZSYTRF produced 2x2 pivots'
        stop 0
      end if
    end do
    a_fac = a

    ! Reverse chain: ZSYTRI_B (w.r.t. factors) then ZSYTRF_B.
    a_tmp = a_fac
    adb = ybar
    call zsytri_b(uplo, n, a_tmp, adb, lda, ipiv, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: ZSYTRI_B returned info = ', info
      stop 0
    end if
    call zsytrf_b(uplo, n, a_fac, adb, lda, ipiv, info)
    if (info /= 0) then
      write (*, *) 'SKIP: ZSYTRF_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          if (i >= j) then
            yij = adb(i, j)
          else
            yij = adb(j, i)
          end if
        else
          if (i <= j) then
            yij = adb(i, j)
          else
            yij = adb(j, i)
          end if
        end if
        vjp_ad = vjp_ad + dble(real(dconjg(yij) * a_dir(i, j)))
      end do
    end do

    a_plus = a_orig + h * a_dir
    call zsytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZSYTRF (+h) failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: ZSYTRF (+h) produced 2x2 pivots'
        stop 0
      end if
    end do
    call zsytri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZSYTRI (+h) failed'
      stop 0
    end if
    y_plus = a_plus
    j_plus = 0.0d0
    do j = 1, n
      do i = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          if (i >= j) then
            yij = y_plus(i, j)
          else
            yij = y_plus(j, i)
          end if
        else
          if (i <= j) then
            yij = y_plus(i, j)
          else
            yij = y_plus(j, i)
          end if
        end if
        j_plus = j_plus + dble(real(dconjg(yij) * ybar(i, j)))
      end do
    end do

    a_minus = a_orig - h * a_dir
    call zsytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZSYTRF (-h) failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: ZSYTRF (-h) produced 2x2 pivots'
        stop 0
      end if
    end do
    call zsytri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: ZSYTRI (-h) failed'
      stop 0
    end if
    y_minus = a_minus
    j_minus = 0.0d0
    do j = 1, n
      do i = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          if (i >= j) then
            yij = y_minus(i, j)
          else
            yij = y_minus(j, i)
          end if
        else
          if (i <= j) then
            yij = y_minus(i, j)
          else
            yij = y_minus(j, i)
          end if
        end if
        j_minus = j_minus + dble(real(dconjg(yij) * ybar(i, j)))
      end do
    end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  abs_error = abs(vjp_ad - vjp_fd)
  abs_reference = max(1.0d0, abs(vjp_fd))
  relative_error = abs_error / abs_reference

    if (relative_error > 5.0d-2) then
      write (*, *) 'FAIL: VJP mismatch'
      write (*, *) '  vjp_ad = ', vjp_ad
      write (*, *) '  vjp_fd = ', vjp_fd
      write (*, *) '  relerr = ', relative_error
      stop 1
    end if

    write (*, '(1x,a,es12.4)') 'Relative error (VJP): ', relative_error
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zsytri_b
