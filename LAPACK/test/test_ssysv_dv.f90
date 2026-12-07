! Vector forward test for SSYSV_DV vs central FD.
program test_ssysv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_ssysv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  integer, parameter :: lwork = max(1, 100*n)
  real, parameter :: h = 1.0e-3

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  real :: rval(1)
  real :: work(lwork)
  real :: a(lda, n), b(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: ad(ndir, lda, n), ad_orig(ndir, lda, n)
  real :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: central_diff, rel_err, max_err

  external :: ssysv, ssysv_dv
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

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing SSYSV_DV (vector forward)'
    write (*, '(1x,a)') '========================================'

    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1235, MOD(2309+(42 + strict_try - 1)*7, 4096), MOD(3074+(42 + strict_try - 1)*13, 4096), 2*MOD(639+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j + 1, n
          call slarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1)*2.0e0 - 1.0e0)*0.25e0
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -2.5e0*real(n)
        else
          a_orig(j, j) = 2.5e0*real(n)
        end if
      end do

      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1)*2.0e0 - 1.0e0
        end do
      end do

      do idir = 1, ndir
        do j = 1, n
          do i = 1, j
            call slarnv(1, iseed, 1, rval)
            ad_orig(idir, i, j) = rval(1)*2.0e0 - 1.0e0
          end do
        end do
        do j = 1, n
          do i = j + 1, n
            ad_orig(idir, i, j) = ad_orig(idir, j, i)
          end do
        end do
        do j = 1, nrhs
          do i = 1, n
            call slarnv(1, iseed, 1, rval)
            bd_orig(idir, i, j) = rval(1)*2.0e0 - 1.0e0
          end do
        end do
      end do

      strict_ok = lapack_strict_check_ssysv(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (SSYSV) exhausted tries'
      stop 1
    end if

    a = a_orig
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call ssysv_dv(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: SSYSV_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_plus = a_orig + h*ad_orig(idir, :, :)
          b_plus = b_orig + h*bd_orig(idir, :, :)
          call ssysv(uplo, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
            stop 0
          end if

          a_minus = a_orig - h*ad_orig(idir, :, :)
          b_minus = b_orig - h*bd_orig(idir, :, :)
          call ssysv(uplo, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
            stop 0
          end if

          central_diff = (b_plus(i, j) - b_minus(i, j))/(2.0e0*h)
          if (abs(bd(idir, i, j)) > 1.0e-10) then
            rel_err = abs(central_diff - bd(idir, i, j))/abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 2.0e-1) then
            write (*, *) 'FAIL: large rel error idir (i,j)=', idir, i, j, rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_ssysv_dv
