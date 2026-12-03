! Vector forward test for SGETRS_DV vs central FD (TRANS='N' and 'T').
program test_sgetrs_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_sgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir, itrans
  character(len=1) :: trans
  integer :: ipiv(n), iseed(4)
  real :: rval(1)

  real :: a(lda, n), b(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: ad(ndir, lda, n), bd(ndir, ldb, nrhs)
  real :: ad_orig(ndir, lda, n), bd_orig(ndir, ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: central_diff, rel_err, max_err, rel_tol

  external :: sgetrf, sgetrs, sgetrs_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGETRS_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/639, MOD(1120+(42 + strict_try - 1)*7, 4096), MOD(3094+(42 + strict_try - 1)*13, 4096), 2*MOD(92+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0e0 - 1.0e0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          ad_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
      do j = 1, nrhs
        do i = 1, n
          call slarnv(1, iseed, 1, rval)
          bd_orig(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
        end do
      end do
    end do

    strict_ok = lapack_strict_check_sgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check exhausted tries'
    stop 1
  end if

  a = a_orig
  call sgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'ERROR: SGETRF info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do itrans = 1, 2
    if (itrans == 1) then
      trans = 'N'
      rel_tol = 1.0e-2
    else
      trans = 'T'
      rel_tol = 1.5e-2
    end if

    b = b_orig
    call sgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SGETRS info = ', info, ' trans=', trans
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call sgetrs_dv(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: SGETRS_DV returned info = ', info, ' trans=', trans
      stop 1
    end if

    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_plus = a_orig + h * ad_orig(idir, :, :)
          b_plus = b_orig + h * bd_orig(idir, :, :)
          call sgetrf(n, n, a_plus, lda, ipiv, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + SGETRF failed, info = ', info_fd
            stop 0
          end if
          call sgetrs(trans, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + SGETRS failed, info = ', info_fd
            stop 0
          end if

          a_minus = a_orig - h * ad_orig(idir, :, :)
          b_minus = b_orig - h * bd_orig(idir, :, :)
          call sgetrf(n, n, a_minus, lda, ipiv, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - SGETRF failed, info = ', info_fd
            stop 0
          end if
          call sgetrs(trans, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - SGETRS failed, info = ', info_fd
            stop 0
          end if

          central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0e0 * h)
          if (abs(bd(idir, i, j)) > 1.0e-10) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > rel_tol) then
            write (*, *) 'FAIL: trans=', trans, ' idir,i,j,rel_err = ', idir, i, j, rel_err
            stop 1
          end if
        end do
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgetrs_dv
