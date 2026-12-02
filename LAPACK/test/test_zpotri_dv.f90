! Vector forward test: ZPOTRI_DV vs central FD.
program test_zpotri_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zpotri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  double precision, parameter :: h = 1.0d-3
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  double precision :: rr(1), ri(1)
  complex*16 :: a(lda, n), ad(ndir, lda, n)
  complex*16 :: a_orig(lda, n), ad_orig(ndir, lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: y_plus(lda, n), y_minus(lda, n)
  real :: rel_err, max_err
  complex*16 :: central_diff

  external :: zpotrf, zpotri, zpotri_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZPOTRI_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1586, MOD(3046+(42 + strict_try - 1)*7, 4096), MOD(1873+(42 + strict_try - 1)*13, 4096), 2*MOD(2029+(42 + strict_try - 1)*19, 2048)+1/)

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

    do idir = 1, ndir
      do j = 1, n
        do i = j, n
          if (i == j) then
            call dlarnv(1, iseed, 1, rr)
            ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, 0.0e0, 8)
          else
            call dlarnv(1, iseed, 1, rr)
            call dlarnv(1, iseed, 1, ri)
            ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 8)
          end if
        end do
      end do
      do j = 1, n
        do i = 1, j - 1
          ad_orig(idir, i, j) = dconjg(ad_orig(idir, j, i))
        end do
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
  call zpotri_dv(uplo, n, a, ad, lda, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: ZPOTRI_DV returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do idir = 1, ndir
    ! Only entries in the stored triangle are defined by ZPOTRI when UPLO='L'.
    do j = 1, n
      do i = j, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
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

        a_minus = a_orig - h * ad_orig(idir, :, :)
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
end program test_zpotri_dv

