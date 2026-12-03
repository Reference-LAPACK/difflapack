! Test SPOTRS_D vs central FD (primal: SPOTRF + SPOTRS; FD via SPOSV on perturbed A,B).
program test_spotrs_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sposv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-4

  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iseed(4)
  real :: rval(1)
  real :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  real :: max_err, rel_err, central_diff

  external :: spotrf, spotrs, spotrs_d, sposv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SPOTRS_D (forward Cholesky solve)'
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
      iseed = (/3320, MOD(2454+(42 + strict_try - 1)*7, 4096), MOD(434+(42 + strict_try - 1)*13, 4096), 2*MOD(171+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, j
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_orig(i, j) = a_orig(j, i)
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do j = 1, n
      do i = 1, j
        call slarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ad_orig(i, j) = ad_orig(j, i)
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

      strict_ok = lapack_strict_check_sposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SPOSV) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    call spotrf(uplo, n, a, lda, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SPOTRF info = ', info
      stop 1
    end if
    b = b_orig
    call spotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SPOTRS info = ', info
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call spotrs_d(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SPOTRS_D returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
      a_plus = a_orig + h * ad_orig
      b_plus = b_orig + h * bd_orig
      call sposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
        stop 0
      end if

      a_minus = a_orig - h * ad_orig
      b_minus = b_orig - h * bd_orig
      call sposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
        stop 0
      end if

      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-10) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 5.0e-3) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_spotrs_d
