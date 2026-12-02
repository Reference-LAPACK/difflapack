! Test DPOTRI_D vs central FD (SPD inverse via Cholesky).
program test_dpotri_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dposv
  implicit none

  integer, parameter :: n = 5, lda = n
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), ad(lda, n)
  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: y_plus(lda, n), y_minus(lda, n)
  double precision :: max_err, rel_err, central_diff

  external :: dpotrf, dpotri, dpotri_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPOTRI_D (forward inverse tangent)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/725, MOD(3803+(42 + strict_try - 1)*7, 4096), MOD(1891+(42 + strict_try - 1)*13, 4096), 2*MOD(280+(42 + strict_try - 1)*19, 2048)+1/)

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

    do j = 1, n
      do i = 1, j
        call dlarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ad_orig(i, j) = ad_orig(j, i)
      end do
    end do

    strict_ok = lapack_strict_check_dposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DPOTRI) exhausted tries'
    stop 1
  end if

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    a = a_orig
    ad = ad_orig
    call dpotrf(uplo, n, a, lda, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DPOTRF failed'
      stop 0
    end if
    call dpotri_d(uplo, n, a, ad, lda, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DPOTRI_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    ! Only entries in the stored triangle are defined by DPOTRI.
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
          a_plus = a_orig + h * ad_orig
          call dpotrf(uplo, n, a_plus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRF (+h) failed'
            stop 0
          end if
          call dpotri(uplo, n, a_plus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRI (+h) failed'
            stop 0
          end if
          y_plus = a_plus

          a_minus = a_orig - h * ad_orig
          call dpotrf(uplo, n, a_minus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRF (-h) failed'
            stop 0
          end if
          call dpotri(uplo, n, a_minus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRI (-h) failed'
            stop 0
          end if
          y_minus = a_minus

          central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0d0 * h)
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
      else
        do i = 1, j
          a_plus = a_orig + h * ad_orig
          call dpotrf(uplo, n, a_plus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRF (+h) failed'
            stop 0
          end if
          call dpotri(uplo, n, a_plus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRI (+h) failed'
            stop 0
          end if
          y_plus = a_plus

          a_minus = a_orig - h * ad_orig
          call dpotrf(uplo, n, a_minus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRF (-h) failed'
            stop 0
          end if
          call dpotri(uplo, n, a_minus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRI (-h) failed'
            stop 0
          end if
          y_minus = a_minus

          central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0d0 * h)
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
      end if
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dInv): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpotri_d

