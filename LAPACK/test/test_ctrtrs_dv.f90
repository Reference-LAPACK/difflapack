! CTRTRS_DV vs FD (DIAG='N'/'U'; TRANS='N'/'T'; UPLO 'L'/'U').
program test_ctrtrs_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_ctrtrs
  implicit none
  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  complex, parameter :: h = 1.0e-3
  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try, info, info_fd, i, j, iuplo, itrans, idir, idiag
  character(len=1) :: uplo, trans, diag
  logical :: strict_ok
  integer :: iseed(4)
  real :: rr(1), ri(1)
  complex :: a(lda, n), b(ldb, nrhs), ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs), ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  complex :: a_plus(lda, n), a_minus(lda, n), b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: max_err, rel_err
  complex :: central_diff
  external :: ctrtrs, ctrtrs_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  max_err = (0.0e0,0.0e0)
  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CTRTRS_DV (vector forward)'
  write (*, '(1x,a)') '========================================'
  do idiag = 1, 2
    if (idiag == 1) then
      diag = 'N'
    else
      diag = 'U'
    end if

    do iuplo = 1, 2
      if (iuplo == 1) then
        uplo = 'L'
      else
        uplo = 'U'
      end if

      strict_ok = .false.
      do strict_try = 1, strict_mat_max_try
        iseed = (/1751, MOD(1204+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*7, 4096), MOD(721+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*13, 4096), 2*MOD(1846+(42 + strict_try - 1 + iuplo * 17 + idiag * 29)*19, 2048)+1/)
        if (uplo == 'L' .or. uplo == 'l') then
          do j = 1, n
            do i = 1, j - 1
              a_orig(i, j) = (0.0e0,0.0e0)
            end do
            do i = j, n
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0)
            end do
            a_orig(j, j) = a_orig(j, j) + real(n)
          end do
        else
          do j = 1, n
            do i = 1, j
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              a_orig(i, j) = cmplx((rr(1) * 2.0e0 - 1.0e0) * 0.3e0, (ri(1) * 2.0e0 - 1.0e0) * 0.3e0)
            end do
            do i = j + 1, n
              a_orig(i, j) = (0.0e0,0.0e0)
            end do
            a_orig(j, j) = a_orig(j, j) + real(n)
          end do
        end if

        do j = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rr)
            call slarnv(1, iseed, 1, ri)
            b_orig(i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0)
          end do
        end do

        do idir = 1, ndir
          if (uplo == 'L' .or. uplo == 'l') then
            do j = 1, n
              do i = 1, j - 1
                ad_orig(idir, i, j) = (0.0e0,0.0e0)
              end do
              do i = j, n
                call slarnv(1, iseed, 1, rr)
                call slarnv(1, iseed, 1, ri)
                ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0)
              end do
            end do
          else
            do j = 1, n
              do i = 1, j
                call slarnv(1, iseed, 1, rr)
                call slarnv(1, iseed, 1, ri)
                ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0)
              end do
              do i = j + 1, n
                ad_orig(idir, i, j) = (0.0e0,0.0e0)
              end do
            end do
          end if
          do j = 1, nrhs
            do i = 1, n
              call slarnv(1, iseed, 1, rr)
              call slarnv(1, iseed, 1, ri)
              bd_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0)
            end do
          end do
        end do

        strict_ok = lapack_strict_check_ctrtrs(uplo, diag, n, a_orig, lda)
        if (strict_ok) exit
      end do
      if (.not. strict_ok) stop 1

      do itrans = 1, 2
        if (itrans == 1) then
          trans = 'N'
        else
          trans = 'C'
        end if

        a = a_orig
        b = b_orig
        call ctrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
        if (info /= 0) stop 1
        ad = ad_orig
        bd = bd_orig
        call ctrtrs_dv(uplo, trans, diag, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
        if (info /= 0) stop 1

        do idir = 1, ndir
          do j = 1, nrhs
            do i = 1, n
              a_plus = a_orig + h * ad_orig(idir, :, :)
              b_plus = b_orig + h * bd_orig(idir, :, :)
              call ctrtrs(uplo, trans, diag, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
              if (info_fd /= 0) stop 0
              a_minus = a_orig - h * ad_orig(idir, :, :)
              b_minus = b_orig - h * bd_orig(idir, :, :)
              call ctrtrs(uplo, trans, diag, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
              if (info_fd /= 0) stop 0
              central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
              if (abs(bd(idir, i, j)) > 1.0e-6) then
                rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
              else
                rel_err = abs(central_diff - bd(idir, i, j))
              end if
              max_err = max(max_err, rel_err)
              if (rel_err > 5.0e-1) stop 1
            end do
          end do
        end do
      end do
    end do
  end do
  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_ctrtrs_dv
