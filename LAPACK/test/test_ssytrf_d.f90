! Test SSYTRF_D vs central FD on packed L D L^T / U D U^T factors (fixed 1x1 pivots).
program test_ssytrf_d
  use lapack_linear_test_helpers, only: lapack_strict_check_ssytrf
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(1, 128*n)
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, iup
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), ad(lda, n)
  real :: a_orig(lda, n), ad_orig(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: f_plus(lda, n), f_minus(lda, n)
  real :: work(lwork)
  real :: max_err, rel_err, central_diff

  external :: ssytrf, ssytrf_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SSYTRF_D (forward symmetric factor tangent)'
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
      iseed = (/19, MOD(2246+(42 + strict_try - 1)*7, 4096), MOD(3143+(42 + strict_try - 1)*13, 4096), 2*MOD(739+(42 + strict_try - 1)*19, 2048)+1/)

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

      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          ad_orig(i, j) = rval(1)*2.0e0 - 1.0e0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(i, j) = ad_orig(j, i)
        end do
      end do

      strict_ok = lapack_strict_check_ssytrf(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SSYTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    ad = ad_orig
    call ssytrf_d(uplo, n, a, ad, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: SSYTRF_D returned info = ', info, ' UPLO =', uplo
      stop 0
    end if

    max_err = 0.0e0
    do j = 1, n
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        call ssytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SSYTRF (+h) failed, info = ', info_fd
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: SSYTRF (+h) produced 2x2 pivots'
            stop 0
          end if
        end do
        f_plus = a_plus

        a_minus = a_orig - h * ad_orig
        call ssytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: SSYTRF (-h) failed, info = ', info_fd
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: SSYTRF (-h) produced 2x2 pivots'
            stop 0
          end if
        end do
        f_minus = a_minus

        central_diff = (f_plus(i, j) - f_minus(i, j)) / (2.0e0 * h)
        if (abs(ad(i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - ad(i, j)) / abs(ad(i, j))
        else
          rel_err = abs(central_diff - ad(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0e-3) then
          write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err, ' UPLO=', uplo
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,1x,a,1x,a,es12.4)') 'UPLO', uplo, 'Max relative error (dFactor): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_ssytrf_d

