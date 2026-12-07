! CPOTRS_D vs FD (CPOTRF + CPOTRS; FD via CPOSV on perturbed A,B).
program test_cpotrs_d
  use lapack_linear_test_helpers, only: lapack_strict_check_cposv
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo
  integer :: iup
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j
  logical :: strict_ok
  integer :: iseed(4)
  real :: rr(1), ri(1), max_err, rel_err
  complex :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(lda, n), bd_orig(ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: x_plus(ldb, nrhs), x_minus(ldb, nrhs), central_diff
  external :: cpotrf, cpotrs, cpotrs_d, cposv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
    iseed = (/623, MOD(840+(42 + strict_try - 1)*7, 4096), MOD(3916+(42 + strict_try - 1)*13, 4096), 2*MOD(343+(42 + strict_try - 1)*19, 2048)+1/)
    do j = 1, n
      do i = j, n
        if (i == j) then
          call slarnv(1, iseed, 1, rr)
          a_orig(i, j) = cmplx(real(n) + rr(1), 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0, 4)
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
          ad_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, 0.0e0, 4)
        else
          call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
          ad_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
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
    strict_ok = lapack_strict_check_cposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
    if (.not. strict_ok) stop 1

    a = a_orig
    call cpotrf(uplo, n, a, lda, info)
    if (info /= 0) stop 1
    b = b_orig
    call cpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info /= 0) stop 1
    ad = ad_orig
    bd = bd_orig
    call cpotrs_d(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
    if (info /= 0) stop 1

    max_err = 0.0e0
    do j = 1, nrhs
      do i = 1, n
      a_plus = a_orig + h * ad_orig
      b_plus = b_orig + h * bd_orig
      call cposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      a_minus = a_orig - h * ad_orig
      b_minus = b_orig - h * bd_orig
      call cposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
      if (info_fd /= 0) stop 0
      x_plus = b_plus
      x_minus = b_minus
      central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-6) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) stop 1
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cpotrs_d
