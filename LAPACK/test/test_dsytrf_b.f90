! Scalar reverse test: J = sum stored triangle F_ij * Fbar_ij with symmetric Fbar on A;
! vjp_ad uses symmetric pairing with DSYTRF_B output (stored triangle only).
program test_dsytrf_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dsytrf
  implicit none

  external :: dsytrf, dsytrf_b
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

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, iup
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), a_orig(lda, n)
  double precision :: adb(lda, n), fbar(lda, n)
  ! Symmetric pairing for vjp_ad: DSYTRF_B fills only the stored triangle; off-diagonal
  ! cotangent on A is symmetrized into lower entries (see SYTRB_SYM_PROJECT).
  double precision :: a_dir(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: f_plus(lda, n), f_minus(lda, n)
  double precision :: work(lwork)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus
  double precision :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DSYTRF_B (reverse symmetric factor)'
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
      iseed = (/2446, MOD(2333+(42 + strict_try - 1)*7, 4096), MOD(1153+(42 + strict_try - 1)*13, 4096), 2*MOD(1681+(42 + strict_try - 1)*19, 2048)+1/)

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
          fbar(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          fbar(i, j) = fbar(j, i)
        end do
      end do
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          a_dir(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir(i, j) = a_dir(j, i)
        end do
      end do

      strict_ok = lapack_strict_check_dsytrf(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSYTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call dsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYTRF returned info = ', info, ' UPLO =', uplo
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF produced 2x2 pivots, UPLO =', uplo
        stop 0
      end if
    end do

    adb = fbar
    call dsytrf_b(uplo, n, a, adb, lda, ipiv, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYTRF_B returned info = ', info, ' UPLO =', uplo
      stop 0
    end if

    vjp_ad = 0.0d0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        vjp_ad = vjp_ad + adb(j, j) * a_dir(j, j)
        do i = j + 1, n
          vjp_ad = vjp_ad + adb(i, j) * (a_dir(i, j) + a_dir(j, i))
        end do
      end do
    else
      do j = 1, n
        vjp_ad = vjp_ad + adb(j, j) * a_dir(j, j)
        do i = 1, j - 1
          vjp_ad = vjp_ad + adb(i, j) * (a_dir(i, j) + a_dir(j, i))
        end do
      end do
    end if

    a_plus = a_orig + h * a_dir
    call dsytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYTRF (+h) info = ', info_fd, ' UPLO =', uplo
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF (+h) produced 2x2 pivots, UPLO =', uplo
        stop 0
      end if
    end do
    f_plus = a_plus
    j_plus = 0.0d0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_plus = j_plus + f_plus(i, j) * fbar(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_plus = j_plus + f_plus(i, j) * fbar(i, j)
        end do
      end do
    end if

    a_minus = a_orig - h * a_dir
    call dsytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: DSYTRF (-h) info = ', info_fd, ' UPLO =', uplo
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF (-h) produced 2x2 pivots, UPLO =', uplo
        stop 0
      end if
    end do
    f_minus = a_minus
    j_minus = 0.0d0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_minus = j_minus + f_minus(i, j) * fbar(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_minus = j_minus + f_minus(i, j) * fbar(i, j)
        end do
      end do
    end if

    vjp_fd = (j_plus - j_minus) / (2.0d0 * h)

    abs_error = abs(vjp_ad - vjp_fd)
    abs_reference = max(1.0d0, abs(vjp_fd))
    relative_error = abs_error / abs_reference
    has_large_errors = (relative_error > 1.0d-3)

    if (has_large_errors) then
      write (*, *) 'FAIL: VJP mismatch, UPLO =', uplo
      write (*, *) '  vjp_ad = ', vjp_ad
      write (*, *) '  vjp_fd = ', vjp_fd
      write (*, *) '  relerr = ', relative_error
      stop 1
    end if

    write (*, '(1x,a,es12.4)') 'Relative error (VJP): ', relative_error
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dsytrf_b

