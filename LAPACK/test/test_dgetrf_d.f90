! Test DGETRF_D vs central FD on packed LU factors (square, fixed pivots).
program test_dgetrf_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dgetrf
  implicit none

  integer, parameter :: n = 5, lda = n
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), ad(lda, n)
  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: lu_plus(lda, n), lu_minus(lda, n)
  double precision :: max_err, rel_err, central_diff

  external :: dgetrf, dgetrf_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGETRF_D (forward LU tangent)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/525, MOD(1002+(42 + strict_try - 1)*7, 4096), MOD(1435+(42 + strict_try - 1)*13, 4096), 2*MOD(139+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dgetrf(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGETRF) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call dgetrf_d(n, n, a, ad, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'ERROR: DGETRF_D returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do j = 1, n
    do i = 1, n
      a_plus = a_orig + h * ad_orig
      call dgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DGETRF (+h) failed, info = ', info_fd
        stop 0
      end if
      lu_plus = a_plus

      a_minus = a_orig - h * ad_orig
      call dgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DGETRF (-h) failed, info = ', info_fd
        stop 0
      end if
      lu_minus = a_minus

      central_diff = (lu_plus(i, j) - lu_minus(i, j)) / (2.0d0 * h)
      if (abs(ad(i, j)) > 1.0d-10) then
        rel_err = abs(central_diff - ad(i, j)) / abs(ad(i, j))
      else
        rel_err = abs(central_diff - ad(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 5.0d-3) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dLU): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dgetrf_d
