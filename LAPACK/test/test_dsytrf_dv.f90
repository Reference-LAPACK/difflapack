! Vector forward test: DSYTRF_DV vs central FD.
program test_dsytrf_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dsytrf
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  integer, parameter :: lwork = max(1, 128*n)
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir, k, ii, jj
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)
  ! Tapenade-style vector layout: leading dimension is direction
  double precision :: a(lda, n), ad(ndir, lda, n)
  double precision :: a_orig(lda, n), ad_orig(ndir, lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: f_plus(lda, n), f_minus(lda, n)
  double precision :: work(lwork)
  double precision :: rel_err, max_err, central_diff

  external :: dsytrf, dsytrf_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DSYTRF_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/975, MOD(3246+(42 + strict_try - 1)*7, 4096), MOD(3204+(42 + strict_try - 1)*13, 4096), 2*MOD(1039+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j + 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1)*2.0d0 - 1.0d0) * 0.25d0
        a_orig(j, i) = a_orig(i, j)
      end do
      if (mod(j, 2) == 0) then
        a_orig(j, j) = -3.0d0*dble(n)
      else
        a_orig(j, j) = 3.0d0*dble(n)
      end if
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          ad_orig(idir, i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(idir, i, j) = ad_orig(idir, j, i)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_dsytrf(uplo, n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DSYTRF) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call dsytrf_dv(uplo, n, a, ad, lda, ipiv, work, lwork, info, ndir)
  if (info /= 0) then
    write (*, *) 'SKIP: DSYTRF_DV returned info = ', info
    stop 0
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
        call dsytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DSYTRF (+h) failed'
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: DSYTRF (+h) produced 2x2 pivots'
            stop 0
          end if
        end do
        f_plus = a_plus

        do jj = 1, n
          do ii = 1, n
            a_minus(ii, jj) = a_orig(ii, jj) - h * ad_orig(idir, ii, jj)
          end do
        end do
        call dsytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DSYTRF (-h) failed'
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: DSYTRF (-h) produced 2x2 pivots'
            stop 0
          end if
        end do
        f_minus = a_minus

        central_diff = (f_plus(i, j) - f_minus(i, j)) / (2.0d0 * h)
        if (abs(ad(idir, i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - ad(idir, i, j)) / abs(ad(idir, i, j))
        else
          rel_err = abs(central_diff - ad(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: large rel error (idir,i,j)=', idir, i, j, ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (vector dFactor): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dsytrf_dv

