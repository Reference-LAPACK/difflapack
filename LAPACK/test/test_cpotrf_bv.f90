! Vector reverse test: CPOTRF_BV vs per-direction CPOTRF_B and vs FD.
program test_cpotrf_bv
  use lapack_linear_test_helpers, only: lapack_strict_check_cpotrf
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 3
  real, parameter :: h = 1.0e-3
  real, parameter :: fail_tol = 1.5e-1
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  external :: cpotrf, cpotrf_b, cpotrf_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), a_orig(lda, n)
  complex :: adb_bv(ndir, lda, n), adb_ref(ndir, lda, n)
  complex :: adb_tmp(lda, n)
  complex :: lbar(ndir, lda, n)
  complex :: a_dir(lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: l_plus(lda, n), l_minus(lda, n)
  complex :: work(lda, n, 3, ndir)
  real :: vjp_ad, vjp_fd, j_plus, j_minus
  real :: abs_error, abs_reference, relative_error
  real :: err_a, max_err_ab, max_err_fd
  logical :: suite_ok

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CPOTRF_BV (vector reverse)'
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
      iseed = (/658, MOD(562+(42 + strict_try - 1)*7, 4096), MOD(1003+(42 + strict_try - 1)*13, 4096), 2*MOD(1615+(42 + strict_try - 1)*19, 2048)+1/)

      if (uplo == 'L' .or. uplo == 'l') then
        do j = 1, n
          do i = j, n
            if (i == j) then
              call slarnv(1, iseed, 1, rr)
              a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 4)
            else
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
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
              call slarnv(1, iseed, 1, rr)
              a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 4)
            else
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = j + 1, n
            a_orig(i, j) = conjg(a_orig(j, i))
          end do
        end do
      end if

      do idir = 1, ndir
        do j = 1, n
          do i = 1, n
            lbar(idir, i, j) = cmplx(0.0e0, 0.0e0, 4)
          end do
        end do
        if (uplo == 'L' .or. uplo == 'l') then
          do j = 1, n
            do i = j, n
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              lbar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
            end do
          end do
        else
          do j = 1, n
            do i = 1, j
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              lbar(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
            end do
          end do
        end if
      end do

      if (uplo == 'L' .or. uplo == 'l') then
        do j = 1, n
          do i = j, n
            if (i == j) then
              call slarnv(1, iseed, 1, rr)
              a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 4)
            else
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = 1, j - 1
            a_dir(i, j) = conjg(a_dir(j, i))
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            if (i == j) then
              call slarnv(1, iseed, 1, rr)
              a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 4)
            else
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              a_dir(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = j + 1, n
            a_dir(i, j) = conjg(a_dir(j, i))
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

  suite_ok = .true.

  adb_bv = lbar
  call cpotrf_bv(uplo, n, a, adb_bv, lda, info, ndir, work)
  if (info /= 0) then
    write (*, *) 'SKIP: CPOTRF_BV info = ', info
    stop 0
  end if

  do idir = 1, ndir
    adb_ref(idir, :, :) = lbar(idir, :, :)
    adb_tmp(:, :) = adb_ref(idir, :, :)
    call cpotrf_b(uplo, n, a, adb_tmp, lda, info, work(1, 1, 1, 1))
    adb_ref(idir, :, :) = adb_tmp(:, :)
    if (info /= 0) then
      write (*, *) 'SKIP: CPOTRF_B ref info = ', info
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
        vjp_ad = vjp_ad + real(real(conjg(adb_bv(idir, i, j)) * a_dir(i, j)))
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
          j_plus = j_plus + real(real(conjg(l_plus(i, j)) * lbar(idir, i, j)))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_plus = j_plus + real(real(conjg(l_plus(i, j)) * lbar(idir, i, j)))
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
          j_minus = j_minus + real(real(conjg(l_minus(i, j)) * lbar(idir, i, j)))
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          j_minus = j_minus + real(real(conjg(l_minus(i, j)) * lbar(idir, i, j)))
        end do
      end do
    end if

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
end program test_cpotrf_bv

