! Reverse test: J = sum_ij Ybar_ij * inv(A)_ij; ZGETRI_B vs FD.
program test_zgetri_reverse
  use lapack_linear_test_helpers, only: lapack_strict_check_zgetri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(10 * n, n * n)
  double precision, parameter :: h = 1.0d-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: zgetrf, zgetri, zgetri_b

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), seed_array(33)
  real :: rr, ri
  complex*16 :: a(lda, n), a_orig(lda, n)
  complex*16 :: adb(lda, n), y_bar(lda, n)
  complex*16 :: a_dir(lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: work(lwork)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  logical :: has_large_errors

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZGETRI_B (reverse inverse)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)

    do j = 1, n
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        a_orig(i, j) = cmplx((rr * 2.0e0 - 1.0e0) * 0.3e0, (ri * 2.0e0 - 1.0e0) * 0.3e0, 8)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 8)
    end do

    do j = 1, n
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        a_dir(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 8)
        call random_number(rr)
        call random_number(ri)
        y_bar(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 8)
      end do
    end do

    strict_ok = lapack_strict_check_zgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (ZGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  call zgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZGETRF info = ', info
    stop 0
  end if
  call zgetri(n, a, lda, ipiv, work, lwork, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZGETRI info = ', info
    stop 0
  end if

  adb = y_bar
  call zgetri_b(n, a, adb, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZGETRI_B info = ', info
    stop 0
  end if

  vjp_ad = sum(dble(real(dconjg(adb) * a_dir)))

  a_plus = a_orig + h * a_dir
  call zgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: ZGETRF (+h)'
    stop 0
  end if
  call zgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: ZGETRI (+h)'
    stop 0
  end if
  j_plus = sum(dble(real(dconjg(a_plus) * y_bar)))

  a_minus = a_orig - h * a_dir
  call zgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: ZGETRF (-h)'
    stop 0
  end if
  call zgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
  if (info_fd /= 0) then
    write (*, *) 'SKIP: ZGETRI (-h)'
    stop 0
  end if
  j_minus = sum(dble(real(dconjg(a_minus) * y_bar)))

  vjp_fd = (j_plus - j_minus) / (2.0d0 * h)

  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  relative_error = abs_error / abs_reference
  has_large_errors = relative_error > 5.0e-2

  write (*, '(1x,a,es12.4)') 'Relative error (VJP vs FD): ', relative_error
  if (has_large_errors) then
    write (*, *) 'FAIL: VJP mismatch vs finite differences'
    stop 1
  end if

  write (*, '(1x,a)') 'PASS: Adjoint matches finite differences.'
end program test_zgetri_reverse
