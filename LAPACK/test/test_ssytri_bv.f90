! Vector reverse test: SSYTRI_BV vs per-direction SSYTRI_B and vs FD.
program test_ssytri_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_ssytri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  integer, parameter :: lwork = max(1, 128*n)
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 1.0e-3
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: ssytrf, ssytri, ssytri_b, ssytri_bv, ssytrf_b, ssytrf_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, k, idir
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), a_orig(lda, n), a_fac(lda, n), a_tmp(lda, n)
  ! Tapenade-style vector layout: leading dimension is direction
  real :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  real :: adb_tmp(lda, n)
  real :: ybar(ndir, lda, n)
  real :: a_dir(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: y_plus(lda, n), y_minus(lda, n)
  real :: wbar(ndir, lda, n)
  real :: work(lwork)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, max_err_ab, max_err_fd
  real :: yij
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SSYTRI_BV (vector reverse)'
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
      iseed = (/2753, MOD(1080+(42 + strict_try - 1)*7, 4096), MOD(3915+(42 + strict_try - 1)*13, 4096), 2*MOD(719+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j + 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1)*2.0e0 - 1.0e0) * 0.25e0
        a_orig(j, i) = a_orig(i, j)
      end do
      if (mod(j, 2) == 0) then
        a_orig(j, j) = -3.0e0*real(n)
      else
        a_orig(j, j) = 3.0e0*real(n)
      end if
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval)
          ybar(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ybar(idir, i, j) = ybar(idir, j, i)
        end do
      end do
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_dir(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_dir(i, j) = a_dir(j, i)
      end do
    end do

      strict_ok = lapack_strict_check_ssytri(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SSYTRI) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call ssytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SSYTRF returned info = ', info
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: SSYTRF produced 2x2 pivots'
        stop 0
      end if
    end do
    a_fac = a

    suite_ok = .true.

    a_tmp = a_fac
    adb_bv = ybar
    call ssytri_bv(uplo, n, a_tmp, adb_bv, lda, ipiv, work, info, ndir)
    if (info /= 0) then
      write (*, *) 'SKIP: SSYTRI_BV info = ', info
      stop 0
    end if
    call ssytrf_bv(uplo, n, a_fac, adb_bv, lda, ipiv, info, ndir)
    if (info /= 0) then
      write (*, *) 'SKIP: SSYTRF_BV info = ', info
      stop 0
    end if

    do idir = 1, ndir
      a_tmp = a_fac
      adb_ref(idir, :, :) = ybar(idir, :, :)
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call ssytri_b(uplo, n, a_tmp, adb_tmp, lda, ipiv, work, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) then
        write (*, *) 'SKIP: SSYTRI_B ref info = ', info
        stop 0
      end if
      adb_tmp(:, :) = adb_ref(idir, :, :)
      call ssytrf_b(uplo, n, a_fac, adb_tmp, lda, ipiv, info)
      adb_ref(idir, :, :) = adb_tmp(:, :)
      if (info /= 0) then
        write (*, *) 'SKIP: SSYTRF_B ref info = ', info
        stop 0
      end if
    end do

  max_err_ab = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        err_a = abs(adb_bv(idir, i, j) - adb_ref(idir, i, j))
        max_err_ab = max(max_err_ab, err_a)
      end do
    end do
  end do
    if (max_err_ab > fail_tol) then
      suite_ok = .false.
      write (*, *) 'FAIL: BV vs B mismatch, max abs err = ', max_err_ab
    end if

  max_err_fd = 0.0e0
  do idir = 1, ndir
    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          if (i >= j) then
            yij = adb_bv(idir, i, j)
          else
            yij = adb_bv(idir, j, i)
          end if
        else
          if (i <= j) then
            yij = adb_bv(idir, i, j)
          else
            yij = adb_bv(idir, j, i)
          end if
        end if
        vjp_ad = vjp_ad + yij * a_dir(i, j)
      end do
    end do

    a_plus = a_orig + h * a_dir
    call ssytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SSYTRF (+h) failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: SSYTRF (+h) produced 2x2 pivots'
        stop 0
      end if
    end do
    call ssytri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SSYTRI (+h) failed'
      stop 0
    end if
    y_plus = a_plus
    j_plus = 0.0e0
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
        j_plus = j_plus + yij * ybar(idir, i, j)
      end do
    end do

    a_minus = a_orig - h * a_dir
    call ssytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SSYTRF (-h) failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv_fd(k) <= 0) then
        write (*, *) 'SKIP: SSYTRF (-h) produced 2x2 pivots'
        stop 0
      end if
    end do
    call ssytri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
    if (info_fd /= 0) then
      write (*, *) 'SKIP: SSYTRI (-h) failed'
      stop 0
    end if
    y_minus = a_minus
    j_minus = 0.0e0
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
        j_minus = j_minus + yij * ybar(idir, i, j)
      end do
    end do

    vjp_fd = (j_plus - j_minus) / (2.0e0 * h)
    abs_error = abs(vjp_ad - vjp_fd)
    abs_reference = max(1.0e0, abs(vjp_fd))
    relative_error = abs_error / abs_reference
    max_err_fd = max(max_err_fd, relative_error)
  end do

    if (max_err_fd > fail_tol) then
      suite_ok = .false.
      write (*, *) 'FAIL: FD mismatch, max rel err = ', max_err_fd
    end if

    if (.not. suite_ok) then
      stop 1
    end if

    write (*, '(1x,a,es12.4)') 'Max abs error (BV vs B): ', max_err_ab
    write (*, '(1x,a,es12.4)') 'Max relative error (FD VJP): ', max_err_fd
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_ssytri_bv
