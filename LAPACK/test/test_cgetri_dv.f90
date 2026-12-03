! Vector forward: CGETRI_DV vs FD.
program test_cgetri_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cgetri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  integer, parameter :: lwork = max(10 * n, n * n)
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), ad(ndir, lda, n)
  complex :: a_orig(lda, n), ad_orig(ndir, lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: inv_plus(lda, n), inv_minus(lda, n)
  complex :: work(lwork)
  real :: rel_err, max_err
  complex :: central_diff

  external :: cgetrf, cgetri, cgetri_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGETRI_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1328, MOD(2099+(42 + strict_try - 1)*7, 4096), MOD(2846+(42 + strict_try - 1)*13, 4096), 2*MOD(1547+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
          ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_cgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call cgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CGETRF failed'
    stop 0
  end if
  call cgetri_dv(n, a, ad, lda, ipiv, work, lwork, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: CGETRI_DV info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        call cgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
        if (info_fd /= 0) stop 0
        call cgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) stop 0
        inv_plus = a_plus

        a_minus = a_orig - h * ad_orig(idir, :, :)
        call cgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
        if (info_fd /= 0) stop 0
        call cgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) stop 0
        inv_minus = a_minus

        central_diff = (inv_plus(i, j) - inv_minus(i, j)) / (2.0e0 * h)
        if (abs(ad(idir, i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - ad(idir, i, j)) / abs(ad(idir, i, j))
        else
          rel_err = abs(central_diff - ad(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) then
          write (*, *) 'FAIL at idir,i,j', idir, i, j, rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error: ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_cgetri_dv
