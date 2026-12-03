! Vector forward test: CPOTRI_DV vs central FD.
program test_cpotri_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cpotri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  real, parameter :: h = 1.0e-3
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), ad(ndir, lda, n)
  complex :: a_orig(lda, n), ad_orig(ndir, lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: y_plus(lda, n), y_minus(lda, n)
  real :: rel_err, max_err
  complex :: central_diff

  external :: cpotrf, cpotri, cpotri_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CPOTRI_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/2990, MOD(2253+(42 + strict_try - 1)*7, 4096), MOD(2283+(42 + strict_try - 1)*13, 4096), 2*MOD(1911+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rr)
            ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 4)
          else
            call slarnv(1, iseed, 1, rr)
            call slarnv(1, iseed, 1, ri)
            ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
          end if
        end do
      end do
      do j = 1, n
        do i = 1, j - 1
          ad_orig(idir, i, j) = conjg(ad_orig(idir, j, i))
        end do
      end do
    end do

    strict_ok = lapack_strict_check_cpotri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CPOTRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call cpotrf(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CPOTRF failed'
    stop 0
  end if
  call cpotri_dv(uplo, n, a, ad, lda, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: CPOTRI_DV returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do idir = 1, ndir
    ! Only entries in the stored triangle are defined by CPOTRI when UPLO='L'.
    do j = 1, n
      do i = j, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        call cpotrf(uplo, n, a_plus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CPOTRF (+h) failed'
          stop 0
        end if
        call cpotri(uplo, n, a_plus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CPOTRI (+h) failed'
          stop 0
        end if
        y_plus = a_plus

        a_minus = a_orig - h * ad_orig(idir, :, :)
        call cpotrf(uplo, n, a_minus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CPOTRF (-h) failed'
          stop 0
        end if
        call cpotri(uplo, n, a_minus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CPOTRI (-h) failed'
          stop 0
        end if
        y_minus = a_minus

        central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0e0 * h)
        if (abs(ad(idir, i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - ad(idir, i, j)) / abs(ad(idir, i, j))
        else
          rel_err = abs(central_diff - ad(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) then
          write (*, *) 'FAIL: large rel error (idir,i,j)=', idir, i, j, ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (vector dInv): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_cpotri_dv

