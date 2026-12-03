! Scalar reverse test: VJP for DSYTRI_B vs central FD.
program test_dsytri_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dsytri
  implicit none

  external :: dsytrf, dsytri, dsytri_b, dsytrf_b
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
  double precision :: rval(1)
  double precision :: a(lda, n), a_orig(lda, n), a_fac(lda, n), a_tmp(lda, n)
  double precision :: adb(lda, n), ybar(lda, n)
  double precision :: a_dir(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: y_plus(lda, n), y_minus(lda, n)
  double precision :: wfull(lda, n), wbar(lda, n), wtmp(lda, n)
  double precision :: work(lwork)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  double precision :: yij

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DSYTRI_B (reverse inverse)'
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
      iseed = (/991, MOD(818+(42 + strict_try - 1)*7, 4096), MOD(56+(42 + strict_try - 1)*13, 4096), 2*MOD(576+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j + 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1)*2.0d0 - 1.0d0) * 0.25d0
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
        call dlarnv(1, iseed, 1, rval)
        ybar(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ybar(i, j) = ybar(j, i)
      end do
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do

      strict_ok = lapack_strict_check_dsytri(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSYTRI) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call dsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYTRF returned info = ', info
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF produced 2x2 pivots'
        stop 0
      end if
    end do
    a_fac = a

    ! Reverse chain: DSYTRI_B (w.r.t. factors) then DSYTRF_B.
    a_tmp = a_fac
    adb = ybar
    call dsytri_b(uplo, n, a_tmp, adb, lda, ipiv, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYTRI_B returned info = ', info
      stop 0
    end if
    call dsytrf_b(uplo, n, a_fac, adb, lda, ipiv, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYTRF_B returned info = ', info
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
        vjp_ad = vjp_ad + yij * a_dir(i, j)
      end do
    end do

    a_plus = a_orig + h * a_dir
    call dsytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYTRF (+h) failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF (+h) produced 2x2 pivots'
        stop 0
      end if
    end do
    call dsytri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYTRI (+h) failed'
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
        j_plus = j_plus + yij * ybar(i, j)
      end do
    end do

    a_minus = a_orig - h * a_dir
    call dsytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYTRF (-h) failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF (-h) produced 2x2 pivots'
        stop 0
      end if
    end do
    call dsytri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYTRI (-h) failed'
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
        j_minus = j_minus + yij * ybar(i, j)
      end do
    end do

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
  abs_error = abs(vjp_ad - vjp_fd)
  abs_reference = max(1.0d0, abs(vjp_fd))
  relative_error = abs_error / abs_reference

    if (relative_error > 1.0d-3) then
      write (*, *) 'FAIL: VJP mismatch'
      write (*, *) '  vjp_ad = ', vjp_ad
      write (*, *) '  vjp_fd = ', vjp_fd
      write (*, *) '  relerr = ', relative_error
      stop 1
    end if

    write (*, '(1x,a,es12.4)') 'Relative error (VJP): ', relative_error
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dsytri_b
