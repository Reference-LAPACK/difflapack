! Test ZHETRF_D vs central FD on packed L D L^T / U D U^T factors (fixed 1x1 pivots).
program test_zhetrf_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zhetrf
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(1, 128*n)
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, iup
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rr(1), ri(1)
  COMPLEX*16 :: a(lda, n), ad(lda, n)
  COMPLEX*16 :: a_orig(lda, n), ad_orig(lda, n)
  COMPLEX*16 :: a_plus(lda, n), a_minus(lda, n)
  COMPLEX*16 :: f_plus(lda, n), f_minus(lda, n)
  COMPLEX*16 :: work(lwork)
  complex*16 :: central_diff_c
  double precision :: max_err, rel_err

  external :: zhetrf, ZHETRF_D
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZHETRF_D (forward Hermitian factor tangent)'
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
      iseed = (/2536, MOD(1815+(42 + strict_try - 1)*7, 4096), MOD(3344+(42 + strict_try - 1)*13, 4096), 2*MOD(1894+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1)*2.0d0 - 1.0d0) * 0.25d0, (ri(1)*2.0d0 - 1.0d0) * 0.25d0, 8)
          a_orig(j, i) = DCONJG(a_orig(i, j))
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -3.0d0*dble(n)
        else
          a_orig(j, j) = 3.0d0*dble(n)
        end if
      end do

      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          ad_orig(i, j) = cmplx(rr(1)*2.0d0 - 1.0d0, ri(1)*2.0d0 - 1.0d0, 8)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(i, j) = ad_orig(j, i)
        end do
      end do

      strict_ok = lapack_strict_check_zhetrf(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (ZHETRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    ad = ad_orig
    call ZHETRF_D(uplo, n, a, ad, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: ZHETRF_D returned info = ', info, ' UPLO =', uplo
      stop 0
    end if

    max_err = 0.0d0
    do j = 1, n
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        call zhetrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZHETRF (+h) failed, info = ', info_fd
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: ZHETRF (+h) produced 2x2 pivots'
            stop 0
          end if
        end do
        f_plus = a_plus

        a_minus = a_orig - h * ad_orig
        call zhetrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZHETRF (-h) failed, info = ', info_fd
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: ZHETRF (-h) produced 2x2 pivots'
            stop 0
          end if
        end do
        f_minus = a_minus

        central_diff_c = (f_plus(i, j) - f_minus(i, j)) / cmplx(2.0d0 * h, 0.0d0, 8)
        rel_err = abs(central_diff_c - ad(i, j)) / max(abs(ad(i, j)), 1.0d-10)
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err, ' UPLO=', uplo
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,1x,a,1x,a,es12.4)') 'UPLO', uplo, 'Max relative error (dFactor): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zhetrf_d

