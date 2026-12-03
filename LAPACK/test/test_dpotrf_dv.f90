! Vector forward test: DPOTRF_DV vs central FD.
program test_dpotrf_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dposv
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), ad(ndir, lda, n)
  double precision :: a_orig(lda, n), ad_orig(ndir, lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: f_plus(lda, n), f_minus(lda, n)
  double precision :: work(lda, n, 3, ndir)
  double precision :: rel_err, max_err, central_diff

  external :: dpotrf, dpotrf_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPOTRF_DV (vector forward)'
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
      iseed = (/3780, MOD(3034+(42 + strict_try - 1)*7, 4096), MOD(1386+(42 + strict_try - 1)*13, 4096), 2*MOD(187+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, j
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_orig(i, j) = a_orig(j, i)
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval)
          ad_orig(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(idir, i, j) = ad_orig(idir, j, i)
        end do
      end do
    end do

      strict_ok = lapack_strict_check_dposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPOTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    ad = ad_orig
    call dpotrf_dv(uplo, n, a, ad, lda, info, ndir, work)
    if (info /= 0) then
      write (*, *) 'ERROR: DPOTRF_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do idir = 1, ndir
      ! Only entries in the stored triangle are defined by DPOTRF.
      do j = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          do i = j, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        call dpotrf(uplo, n, a_plus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOTRF (+h) failed'
          stop 0
        end if
        f_plus = a_plus

        a_minus = a_orig - h * ad_orig(idir, :, :)
        call dpotrf(uplo, n, a_minus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOTRF (-h) failed'
          stop 0
        end if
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
        else
          do i = 1, j
            a_plus = a_orig + h * ad_orig(idir, :, :)
            call dpotrf(uplo, n, a_plus, lda, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: DPOTRF (+h) failed'
              stop 0
            end if
            f_plus = a_plus

            a_minus = a_orig - h * ad_orig(idir, :, :)
            call dpotrf(uplo, n, a_minus, lda, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: DPOTRF (-h) failed'
              stop 0
            end if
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
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (vector dFactor): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpotrf_dv

