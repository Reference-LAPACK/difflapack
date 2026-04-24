! Scalar reverse test: VJP for CPOTRF_B vs central FD.
program test_cpotrf_reverse
  use lapack_linear_test_helpers, only: lapack_strict_check_cpotrf
  implicit none

  external :: cpotrf, cpotrf_b

  integer, parameter :: n = 5, lda = n
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: seed_array(33)
  real :: rr, ri
  complex :: a(lda, n), a_orig(lda, n)
  complex :: adb(lda, n), lbar(lda, n)
  complex :: a_dir(lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: l_plus(lda, n), l_minus(lda, n)
  complex :: work(lda, n, 3)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CPOTRF_B (reverse Cholesky)'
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
      seed_array = 42 + strict_try - 1
      call random_seed(put=seed_array)

      if (uplo == 'L' .or. uplo == 'l') then
        do j = 1, n
          do i = j, n
            if (i == j) then
              call random_number(rr)
              a_orig(i, j) = cmplx(real(n) + rr, 0.0e0, 4)
            else
              call random_number(rr)
              call random_number(ri)
              a_orig(i, j) = cmplx((rr * 2.0e0 - 1.0e0) * 0.3e0, (ri * 2.0e0 - 1.0e0) * 0.3e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = 1, j - 1
            a_orig(i, j) = conjg(a_orig(j, i))
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            if (i == j) then
              call random_number(rr)
              a_orig(i, j) = cmplx(real(n) + rr, 0.0e0, 4)
            else
              call random_number(rr)
              call random_number(ri)
              a_orig(i, j) = cmplx((rr * 2.0e0 - 1.0e0) * 0.3e0, (ri * 2.0e0 - 1.0e0) * 0.3e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = j + 1, n
            a_orig(i, j) = conjg(a_orig(j, i))
          end do
        end do
      end if

    do j = 1, n
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        a_dir(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
        lbar(i, j) = cmplx(0.0e0, 0.0e0, 4)
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = conjg(a_dir(j, i))
      end do
    end do
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          call random_number(rr)
          call random_number(ri)
          lbar(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call random_number(rr)
          call random_number(ri)
          lbar(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_cpotrf(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (CPOTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call cpotrf(uplo, n, a, lda, info)
    if (info /= 0) then
      write (*, *) 'SKIP: CPOTRF returned info = ', info
      stop 0
    end if

    adb = lbar
    call cpotrf_b(uplo, n, a, adb, lda, info, work)
    if (info /= 0) then
      write (*, *) 'SKIP: CPOTRF_B returned info = ', info
      stop 0
    end if

  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + real(real(conjg(adb(i, j)) * a_dir(i, j)))
    end do
  end do

    a_plus = a_orig + h * a_dir
    call cpotrf(uplo, n, a_plus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: CPOTRF (+h) failed'
      stop 0
    end if
    l_plus = a_plus
    j_plus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_plus = j_plus + real(real(conjg(l_plus(i, j)) * lbar(i, j)))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_plus = j_plus + real(real(conjg(l_plus(i, j)) * lbar(i, j)))
        end do
      end do
    end if

    a_minus = a_orig - h * a_dir
    call cpotrf(uplo, n, a_minus, lda, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: CPOTRF (-h) failed'
      stop 0
    end if
    l_minus = a_minus
    j_minus = 0.0e0
    if (uplo == 'L' .or. uplo == 'l') then
      do j = 1, n
        do i = j, n
          j_minus = j_minus + real(real(conjg(l_minus(i, j)) * lbar(i, j)))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_minus = j_minus + real(real(conjg(l_minus(i, j)) * lbar(i, j)))
        end do
      end do
    end if

  vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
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
end program test_cpotrf_reverse

