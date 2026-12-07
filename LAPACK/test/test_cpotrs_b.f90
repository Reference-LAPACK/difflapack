! CPOTRS_B vs FD.
program test_cpotrs_b
  use lapack_linear_test_helpers, only: lapack_strict_check_cposv
  implicit none
  external :: cpotrf, cpotrs, cpotrs_b, cposv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo
  integer :: iup
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j
  logical :: strict_ok
  integer :: iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda,n), b(ldb,nrhs)
  complex :: a_orig(lda,n), b_orig(ldb,nrhs), adb(lda,n), bdb(ldb,nrhs)
  complex :: x_bar(ldb,nrhs), a_dir(lda,n), b_dir(ldb,nrhs)
  complex :: a_plus(lda,n), a_minus(lda,n), b_plus(ldb,nrhs), b_minus(ldb,nrhs)
  real :: vjp_ad, vjp_fd, j_plus, j_minus, abs_error, abs_reference, relative_error
  logical :: bad
  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
    iseed = (/2992, MOD(1911+(42 + strict_try - 1)*7, 4096), MOD(3639+(42 + strict_try - 1)*13, 4096), 2*MOD(75+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = conjg(a_orig(j, i))
      end do
    end do
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        x_bar(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          a_dir(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_dir(i, j) = conjg(a_dir(j, i))
      end do
    end do
    strict_ok = lapack_strict_check_cposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) stop 1
  a = a_orig
  call cpotrf(uplo, n, a, lda, info)
  if (info /= 0) stop 0
  b = b_orig
  call cpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
  if (info /= 0) stop 0
  bdb = x_bar
  call cpotrs_b(uplo, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  if (info /= 0) stop 0
  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + real(real(conjg(adb(i,j)) * a_dir(i,j)))
    end do
  end do
  do j = 1, nrhs
    do i = 1, n
      vjp_ad = vjp_ad + real(real(conjg(bdb(i,j)) * b_dir(i,j)))
    end do
  end do
  a_plus = a_orig + h * a_dir
  b_plus = b_orig + h * b_dir
  call cposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_plus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_plus = j_plus + real(real(conjg(b_plus(i,j)) * x_bar(i,j)))
    end do
  end do
  a_minus = a_orig - h * a_dir
  b_minus = b_orig - h * b_dir
  call cposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
  if (info_fd /= 0) stop 0
  j_minus = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      j_minus = j_minus + real(real(conjg(b_minus(i,j)) * x_bar(i,j)))
    end do
  end do
  vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
  abs_error = abs(vjp_fd - vjp_ad)
  abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  relative_error = abs_error / abs_reference
  bad = relative_error > 2.0e-1
    if (bad) stop 1
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err (VJP vs FD): ', relative_error

end program test_cpotrs_b
