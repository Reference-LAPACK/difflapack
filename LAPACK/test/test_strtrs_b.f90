! STRTRS_B vs FD (DIAG='N'/'U'; TRANS N/T; UPLO L/U).
program test_strtrs_b
  use lapack_linear_test_helpers, only: lapack_strict_check_strtrs
  implicit none
  external :: strtrs, strtrs_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-4
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, iuplo, itrans, idiag
  character(len=1) :: uplo, trans, diag
  logical :: strict_ok
  integer :: iseed(4)
  real :: rval(1)
  real :: a(lda, n), b(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs), adb(lda, n), bdb(ldb, nrhs)
  real :: x_bar(ldb, nrhs), a_dir(lda, n), b_dir(ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: vjp_ad, vjp_fd, j_plus, j_minus, abs_error, abs_reference, relative_error
  real :: max_err
  logical :: bad

  max_err = 0.0e0
  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing STRTRS_B (reverse)'
  write (*, '(1x,a)') '========================================'
  do idiag = 1, 2
    if (idiag == 1) then
      diag = 'N'
    else
      diag = 'U'
    end if

    do iuplo = 1, 2
      if (iuplo == 1) then
        uplo = 'L'
      else
        uplo = 'U'
      end if

      strict_ok = .false.
      do strict_try = 1, strict_mat_max_try
        iseed = (/3905, MOD(2677+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*7, 4096), MOD(3200+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*13, 4096), 2*MOD(1024+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*19, 2048)+1/)
        if (uplo == 'L' .or. uplo == 'l') then
          do j = 1, n
            do i = 1, j - 1
              a_orig(i, j) = 0.0e0
            end do
            do i = j, n
              call slarnv(1, iseed, 1, rval)
              a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3d0
            end do
            a_orig(j, j) = a_orig(j, j) + real(n)
          end do
          do j = 1, n
            do i = 1, j - 1
              a_dir(i, j) = 0.0e0
            end do
            do i = j, n
              call slarnv(1, iseed, 1, rval)
              a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
            end do
          end do
        else
          do j = 1, n
            do i = 1, j
              call slarnv(1, iseed, 1, rval)
              a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3d0
            end do
            do i = j + 1, n
              a_orig(i, j) = 0.0e0
            end do
            a_orig(j, j) = a_orig(j, j) + real(n)
          end do
          do j = 1, n
            do i = 1, j
              call slarnv(1, iseed, 1, rval)
              a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
            end do
            do i = j + 1, n
              a_dir(i, j) = 0.0e0
            end do
          end do
        end if

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
          call slarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
          call slarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do

        strict_ok = lapack_strict_check_strtrs(uplo, diag, n, a_orig, lda)
        if (strict_ok) exit
      end do
      if (.not. strict_ok) stop 1

      do itrans = 1, 2
        if (itrans == 1) then
          trans = 'N'
        else
          trans = 'T'
        end if
        a = a_orig
        b = b_orig
        call strtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
        if (info /= 0) stop 0
        bdb = x_bar
        call strtrs_b(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info)
        if (info /= 0) stop 0
        vjp_ad = 0.0e0
        do j = 1, n
          do i = 1, n
            vjp_ad = vjp_ad + adb(i, j) * a_dir(i, j)
          end do
        end do
        do j = 1, nrhs
          do i = 1, n
            vjp_ad = vjp_ad + bdb(i, j) * b_dir(i, j)
          end do
        end do
        a_plus = a_orig + h * a_dir
        b_plus = b_orig + h * b_dir
        call strtrs(uplo, trans, diag, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        j_plus = 0.0e0
        do j = 1, nrhs
          do i = 1, n
            j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
          end do
        end do
        a_minus = a_orig - h * a_dir
        b_minus = b_orig - h * b_dir
        call strtrs(uplo, trans, diag, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        j_minus = 0.0e0
        do j = 1, nrhs
          do i = 1, n
            j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
          end do
        end do
        vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
        relative_error = abs_error / abs_reference
        max_err = max(max_err, relative_error)
        bad = relative_error > 1.0e-1
        if (bad) stop 1
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max relative error (VJP vs FD): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_strtrs_b
