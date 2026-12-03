! Test SGETRI_D vs central FD on inv(A) (factor + invert + Giles pushforward).
program test_sgetri_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sgetri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(10 * n, n * n)
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rval(1)
  real :: a(lda, n), ad(lda, n)
  real :: a_orig(lda, n), ad_orig(lda, n)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: inv_plus(lda, n), inv_minus(lda, n)
  real :: work(lwork)
  real :: max_err, rel_err, central_diff

  external :: sgetrf, sgetri, sgetri_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGETRI_D (forward inverse tangent)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2287, MOD(3138+(42 + strict_try - 1)*7, 4096), MOD(1508+(42 + strict_try - 1)*13, 4096), 2*MOD(1817+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    strict_ok = lapack_strict_check_sgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (SGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call sgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: SGETRF failed'
    stop 0
  end if
  call sgetri_d(n, a, ad, lda, ipiv, work, lwork, info)
  if (info /= 0) then
    write (*, *) 'ERROR: SGETRI_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do j = 1, n
    do i = 1, n
      a_plus = a_orig + h * ad_orig
      call sgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRF (+h) failed'
        stop 0
      end if
      call sgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRI (+h) failed'
        stop 0
      end if
      inv_plus = a_plus

      a_minus = a_orig - h * ad_orig
      call sgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRF (-h) failed'
        stop 0
      end if
      call sgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: SGETRI (-h) failed'
        stop 0
      end if
      inv_minus = a_minus

      central_diff = (inv_plus(i, j) - inv_minus(i, j)) / (2.0e0 * h)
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

  write (*, '(1x,a,es12.4)') 'Max relative error (d inv): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgetri_d
