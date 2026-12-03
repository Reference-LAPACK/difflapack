! Vector forward: DGETRI_DV vs FD.
program test_dgetri_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dgetri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  integer, parameter :: lwork = max(10 * n, n * n)
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir, ii, jj
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)
  ! Tapenade-style vector layout: leading dimension is direction
  double precision :: a(lda, n), ad(ndir, lda, n)
  double precision :: a_orig(lda, n), ad_orig(ndir, lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: inv_plus(lda, n), inv_minus(lda, n)
  double precision :: work(lwork)
  double precision :: rel_err, max_err, central_diff

  external :: dgetrf, dgetri, dgetrf_dv, dgetri_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGETRI_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/455, MOD(620+(42 + strict_try - 1)*7, 4096), MOD(1973+(42 + strict_try - 1)*13, 4096), 2*MOD(1340+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          ad_orig(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
    end do

    strict_ok = lapack_strict_check_dgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call dgetrf_dv(n, n, a, ad, lda, ipiv, info, ndir)
  if (info /= 0) then
    write (*, *) 'SKIP: DGETRF_DV failed'
    stop 0
  end if
  call dgetri_dv(n, a, ad, lda, ipiv, work, lwork, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DGETRI_DV info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        do jj = 1, n
          do ii = 1, n
            a_plus(ii, jj) = a_orig(ii, jj) + h * ad_orig(idir, ii, jj)
          end do
        end do
        call dgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
        if (info_fd /= 0) stop 0
        call dgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) stop 0
        inv_plus = a_plus

        do jj = 1, n
          do ii = 1, n
            a_minus(ii, jj) = a_orig(ii, jj) - h * ad_orig(idir, ii, jj)
          end do
        end do
        call dgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
        if (info_fd /= 0) stop 0
        call dgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) stop 0
        inv_minus = a_minus

        central_diff = (inv_plus(i, j) - inv_minus(i, j)) / (2.0d0 * h)
        if (abs(ad(idir, i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - ad(idir, i, j)) / abs(ad(idir, i, j))
        else
          rel_err = abs(central_diff - ad(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL at idir,i,j', idir, i, j, rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error: ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dgetri_dv
