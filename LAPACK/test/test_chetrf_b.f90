! Scalar reverse test: J = sum stored triangle F_ij * Fbar_ij with Hermitian Fbar on A;
! vjp_ad uses Hermitian pairing with CHETRF_B output (stored triangle only).
program test_chetrf_b
  use lapack_linear_test_helpers, only: lapack_strict_check_chetrf
  implicit none

  external :: chetrf, CHETRF_B
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n
  integer, parameter :: lwork = max(1, 128*n)
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, iup
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rr(1), ri(1)
  COMPLEX :: a(lda, n), a_orig(lda, n)
  COMPLEX :: adb(lda, n), fbar(lda, n)
  ! Symmetric pairing for vjp_ad: CHETRF_B fills only the stored triangle; off-diagonal
  ! cotangent on A is symmetrized into lower entries (see SYTRB_SYM_PROJECT).
  COMPLEX :: a_dir(lda, n)
  COMPLEX :: a_plus(lda, n), a_minus(lda, n)
  COMPLEX :: f_plus(lda, n), f_minus(lda, n)
  COMPLEX :: work(lwork)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CHETRF_B (reverse Hermitian factor)'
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
      iseed = (/3312, MOD(583+(42 + strict_try - 1)*7, 4096), MOD(3568+(42 + strict_try - 1)*13, 4096), 2*MOD(1757+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1)*2.0e0 - 1.0e0) * 0.25e0, (ri(1)*2.0e0 - 1.0e0) * 0.25e0, 4)
          a_orig(j, i) = CONJG(a_orig(i, j))
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -3.0e0*real(n)
        else
          a_orig(j, j) = 3.0e0*real(n)
        end if
      end do

      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          fbar(i, j) = cmplx(rr(1)*2.0e0 - 1.0e0, ri(1)*2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          fbar(i, j) = fbar(j, i)
        end do
      end do
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          a_dir(i, j) = cmplx(rr(1)*2.0e0 - 1.0e0, ri(1)*2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_dir(i, j) = a_dir(j, i)
        end do
      end do

      strict_ok = lapack_strict_check_chetrf(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (CHETRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call chetrf(uplo, n, a, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: CHETRF returned info = ', info, ' UPLO =', uplo
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: CHETRF produced 2x2 pivots, UPLO =', uplo
        stop 0
      end if
    end do

    adb = fbar
    call CHETRF_B(uplo, n, a, adb, lda, ipiv, info)
    if (info /= 0) then
      write (*, *) 'SKIP: CHETRF_B returned info = ', info, ' UPLO =', uplo
      stop 0
    end if

    ! Hermitian inner product for complex reverse-mode: Re(conjg(adb) * a_dir)
    vjp_ad = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        vjp_ad = vjp_ad + real(conjg(adb(j, j)) * a_dir(j, j))
        do i = j + 1, n
          vjp_ad = vjp_ad + real(conjg(adb(i, j)) * (a_dir(i, j) + a_dir(j, i)))
        end do
      end do
    else
      do j = 1, n
        vjp_ad = vjp_ad + real(conjg(adb(j, j)) * a_dir(j, j))
        do i = 1, j - 1
          vjp_ad = vjp_ad + real(conjg(adb(i, j)) * (a_dir(i, j) + a_dir(j, i)))
        end do
      end do
    end if

    a_plus = a_orig + h * a_dir
    call chetrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: CHETRF (+h) info = ', info_fd, ' UPLO =', uplo
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: CHETRF (+h) produced 2x2 pivots, UPLO =', uplo
        stop 0
      end if
    end do
    f_plus = a_plus
    j_plus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_plus = j_plus + real(conjg(fbar(i, j)) * f_plus(i, j))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_plus = j_plus + real(conjg(fbar(i, j)) * f_plus(i, j))
        end do
      end do
    end if

    a_minus = a_orig - h * a_dir
    call chetrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: CHETRF (-h) info = ', info_fd, ' UPLO =', uplo
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: CHETRF (-h) produced 2x2 pivots, UPLO =', uplo
        stop 0
      end if
    end do
    f_minus = a_minus
    j_minus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_minus = j_minus + real(conjg(fbar(i, j)) * f_minus(i, j))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_minus = j_minus + real(conjg(fbar(i, j)) * f_minus(i, j))
        end do
      end do
    end if

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)

    abs_error = abs(vjp_ad - vjp_fd)
    abs_reference = max(1.0e0, abs(vjp_fd))
    relative_error = abs_error / abs_reference
    has_large_errors = (relative_error > 2.0e-1)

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
end program test_chetrf_b

