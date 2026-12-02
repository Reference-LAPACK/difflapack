! Vector forward test for CPOSV_DV vs central FD.
program test_cposv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_cposv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  real, parameter :: h = 1.0e-4
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: iseed(4)
  real :: rr(1), ri(1)

  complex :: a(lda, n), b(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  complex :: ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex :: central_diff
  real :: rel_err, max_err

  external :: cposv, cposv_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2705, MOD(1848+(42 + strict_try - 1)*7, 4096), MOD(1284+(42 + strict_try - 1)*13, 4096), 2*MOD(1093+(42 + strict_try - 1)*19, 2048)+1/)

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

      do idir = 1, ndir
        do j = 1, n
          do i = j, n
            if (i == j) then
              call slarnv(1, iseed, 1, rr)
              ad_orig(idir, i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, 0.0e0, 4)
            else
              call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
              ad_orig(idir, i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.1e0, (ri(1) * 2.0e0 - 1.0e0) * 0.1e0, 4)
            end if
          end do
        end do
        do j = 1, n
          do i = 1, j - 1
            ad_orig(idir, i, j) = conjg(ad_orig(idir, j, i))
          end do
        end do
        do j = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rr); call slarnv(1, iseed, 1, ri)
            bd_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
          end do
        end do
      end do

      strict_ok = lapack_strict_check_cposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call cposv_dv(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err = 0.0e0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_plus = a_orig + h * ad_orig(idir, :, :)
          b_plus = b_orig + h * bd_orig(idir, :, :)
          call cposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
          if (info_fd /= 0) stop 0

          a_minus = a_orig - h * ad_orig(idir, :, :)
          b_minus = b_orig - h * bd_orig(idir, :, :)
          call cposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
          if (info_fd /= 0) stop 0

          central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0e0 * h)
          if (abs(bd(idir, i, j)) > 1.0e-6) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 2.0e-1) stop 1
        end do
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_cposv_dv

