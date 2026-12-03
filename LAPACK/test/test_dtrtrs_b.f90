! DTRTRS_B vs FD (DIAG='N'/'U'; TRANS N/T; UPLO L/U).
program test_dtrtrs_b
  use lapack_linear_test_helpers, only: lapack_strict_check_dtrtrs
  implicit none
  external :: dtrtrs, dtrtrs_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, iuplo, itrans, idiag
  character(len=1) :: uplo, trans, diag
  logical :: strict_ok
  integer :: iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), b(ldb, nrhs)
  double precision :: a_orig(lda, n), b_orig(ldb, nrhs), adb(lda, n), bdb(ldb, nrhs)
  double precision :: x_bar(ldb, nrhs), a_dir(lda, n), b_dir(ldb, nrhs)
  double precision :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: vjp_ad, vjp_fd, j_plus, j_minus, abs_error, abs_reference, relative_error
  double precision :: max_err
  logical :: bad

  max_err = 0.0d0
  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DTRTRS_B (reverse)'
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
        iseed = (/3771, MOD(2146+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*7, 4096), MOD(2425+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*13, 4096), 2*MOD(670+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*19, 2048)+1/)
        if (uplo == 'L' .or. uplo == 'l') then
          do j = 1, n
            do i = 1, j - 1
              a_orig(i, j) = 0.0d0
            end do
            do i = j, n
              call dlarnv(1, iseed, 1, rval)
              a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
            end do
            a_orig(j, j) = a_orig(j, j) + dble(n)
          end do
          do j = 1, n
            do i = 1, j - 1
              a_dir(i, j) = 0.0d0
            end do
            do i = j, n
              call dlarnv(1, iseed, 1, rval)
              a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
            end do
          end do
        else
          do j = 1, n
            do i = 1, j
              call dlarnv(1, iseed, 1, rval)
              a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
            end do
            do i = j + 1, n
              a_orig(i, j) = 0.0d0
            end do
            a_orig(j, j) = a_orig(j, j) + dble(n)
          end do
          do j = 1, n
            do i = 1, j
              call dlarnv(1, iseed, 1, rval)
              a_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
            end do
            do i = j + 1, n
              a_dir(i, j) = 0.0d0
            end do
          end do
        end if

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
          call dlarnv(1, iseed, 1, rval)
          b_dir(i, j) = rval(1) * 2.0d0 - 1.0d0
          call dlarnv(1, iseed, 1, rval)
          x_bar(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do

        strict_ok = lapack_strict_check_dtrtrs(uplo, diag, n, a_orig, lda)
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
        call dtrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
        if (info /= 0) stop 0
        bdb = x_bar
        call dtrtrs_b(uplo, trans, diag, n, nrhs, a, adb, lda, b, bdb, ldb, info)
        if (info /= 0) stop 0
        vjp_ad = 0.0d0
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
        call dtrtrs(uplo, trans, diag, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        j_plus = 0.0d0
        do j = 1, nrhs
          do i = 1, n
            j_plus = j_plus + b_plus(i, j) * x_bar(i, j)
          end do
        end do
        a_minus = a_orig - h * a_dir
        b_minus = b_orig - h * b_dir
        call dtrtrs(uplo, trans, diag, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0
        j_minus = 0.0d0
        do j = 1, nrhs
          do i = 1, n
            j_minus = j_minus + b_minus(i, j) * x_bar(i, j)
          end do
        end do
        vjp_fd = (j_plus - j_minus) / (2.0d0 * h)
        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
        relative_error = abs_error / abs_reference
        max_err = max(max_err, relative_error)
        bad = relative_error > 1.0d-3
        if (bad) stop 1
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max relative error (VJP vs FD): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dtrtrs_b
