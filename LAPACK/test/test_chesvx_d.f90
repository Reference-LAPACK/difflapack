! Test CHESVX_D vs central FD (FACT='N', Hermitian indefinite, UPLO='L').
program test_chesvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_chesvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  integer, parameter :: lwork = max(1, 100 * n)
  real, parameter :: h = 1.0e-4
  character(len=1), parameter :: fact = 'N', uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), iseed(4)
  real :: rr(1), ri(1)
  real :: rwork(3 * n)
  complex :: work(lwork)
  complex :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  complex :: ad(lda, n), bd(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  real :: max_err, rel_err
  complex :: central_diff
  real :: ferr(nrhs), berr(nrhs), rcond

  external :: chesvx, chesvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CHESVX_D (forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/1322, MOD(75+(42 + strict_try - 1)*7, 4096), MOD(2501+(42 + strict_try - 1)*13, 4096), 2*MOD(631+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j, n
        if (i == j) then
          if (mod(j, 2) == 0) then
            a_orig(i, j) = cmplx(-2.5e0 * real(n), 0.0e0, 4)
          else
            a_orig(i, j) = cmplx(2.5e0 * real(n), 0.0e0, 4)
          end if
        else
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.25e0, (ri(1) * 2.0e0 - 1.0e0) * 0.25e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        a_orig(i, j) = conjg(a_orig(j, i))
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          ad_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          ad_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.08e0, (ri(1) * 2.0e0 - 1.0e0) * 0.08e0, 4)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, j - 1
        ad_orig(i, j) = conjg(ad_orig(j, i))
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
        bd_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_chesvx(uplo, n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CHESVX) exhausted tries'
    stop 1
  end if

  a = a_orig
  af = (0.0e0, 0.0e0)
  b = b_orig
  call chesvx(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, lwork, rwork, info)
  if (info /= 0) then
    write (*, *) 'ERROR: CHESVX returned info = ', info
    stop 1
  end if

  ad = ad_orig
  bd = bd_orig
  call chesvx_d(uplo, n, nrhs, ad, lda, af, ldaf, ipiv, x, ldx, bd, ldb, info)
  if (info /= 0) then
    write (*, *) 'ERROR: CHESVX_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do j = 1, nrhs
    do i = 1, n
      a_plus = a_orig + h * ad_orig
      b_plus = b_orig + h * bd_orig
      af_w = (0.0e0, 0.0e0)
      call chesvx(fact, uplo, n, nrhs, a_plus, lda, af_w, ldaf, ipiv, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, &
          lwork, rwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CHESVX (+h) info = ', info_fd
        stop 0
      end if

      a_minus = a_orig - h * ad_orig
      b_minus = b_orig - h * bd_orig
      af_w = (0.0e0, 0.0e0)
      call chesvx(fact, uplo, n, nrhs, a_minus, lda, af_w, ldaf, ipiv, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, work, &
          lwork, rwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CHESVX (-h) info = ', info_fd
        stop 0
      end if

      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-6) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) then
        write (*, *) 'FAIL: rel_err at (i,j)=', i, j, rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_chesvx_d
