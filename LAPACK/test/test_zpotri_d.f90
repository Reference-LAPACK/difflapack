! Test ZPOTRI_D vs central FD (SPD inverse via Cholesky).
program test_zpotri_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zpotri
  implicit none

  integer, parameter :: n = 5, lda = n
  double precision, parameter :: h = 1.0d-3
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: a(lda, n), ad(lda, n)
  complex*16 :: a_orig(lda, n), ad_orig(lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: y_plus(lda, n), y_minus(lda, n)
  real :: max_err, rel_err
  complex*16 :: central_diff

  external :: zpotrf, zpotri, zpotri_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZPOTRI_D (forward inverse tangent)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3499, MOD(1289+(42 + strict_try - 1)*7, 4096), MOD(3185+(42 + strict_try - 1)*13, 4096), 2*MOD(884+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 8)
        else
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = dconjg(a_orig(j, i))
      end do
    end do

    do j = 1, n
      do i = j, n
        if (i == j) then
          call dlarnv(1, iseed, 1, rr)
          ad_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 8)
        else
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          ad_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        ad_orig(i, j) = dconjg(ad_orig(j, i))
      end do
    end do

    strict_ok = lapack_strict_check_zpotri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (ZPOTRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call zpotrf(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: ZPOTRF failed'
    stop 0
  end if
  call zpotri_d(uplo, n, a, ad, lda, info)
  if (info /= 0) then
    write (*, *) 'ERROR: ZPOTRI_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  ! Only entries in the stored triangle are defined by ZPOTRI when UPLO='L'.
  do j = 1, n
    do i = j, n
      a_plus = a_orig + h * ad_orig
      call zpotrf(uplo, n, a_plus, lda, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZPOTRF (+h) failed'
        stop 0
      end if
      call zpotri(uplo, n, a_plus, lda, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZPOTRI (+h) failed'
        stop 0
      end if
      y_plus = a_plus

      a_minus = a_orig - h * ad_orig
      call zpotrf(uplo, n, a_minus, lda, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZPOTRF (-h) failed'
        stop 0
      end if
      call zpotri(uplo, n, a_minus, lda, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: ZPOTRI (-h) failed'
        stop 0
      end if
      y_minus = a_minus

      central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0d0 * h)
      if (abs(ad(i, j)) > 1.0e-10) then
        rel_err = abs(central_diff - ad(i, j)) / abs(ad(i, j))
      else
        rel_err = abs(central_diff - ad(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dInv): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_zpotri_d

