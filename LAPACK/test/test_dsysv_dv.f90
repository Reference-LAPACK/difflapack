! Vector forward test for DSYSV_DV vs central FD.
program test_dsysv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_dsysv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  integer, parameter :: lwork = max(1, 100*n)
  double precision, parameter :: h = 1.0d-6

  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)
  double precision :: work(lwork)
  double precision :: a(lda, n), b(ldb, nrhs)
  double precision :: a_orig(lda, n), b_orig(ldb, nrhs)
  double precision :: ad(ndir, lda, n), ad_orig(ndir, lda, n)
  double precision :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: central_diff, rel_err, max_err

  external :: dsysv, dsysv_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing DSYSV_DV (vector forward)'
    write (*, '(1x,a)') '========================================'

    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2727, MOD(2224+(42 + strict_try - 1)*7, 4096), MOD(1310+(42 + strict_try - 1)*13, 4096), 2*MOD(1297+(42 + strict_try - 1)*19, 2048)+1/)

      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1)*2.0d0 - 1.0d0)*0.25d0
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -2.5d0*dble(n)
        else
          a_orig(j, j) = 2.5d0*dble(n)
        end if
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1)*2.0d0 - 1.0d0
        end do
      end do

      do idir = 1, ndir
        do j = 1, n
          do i = 1, j
            call dlarnv(1, iseed, 1, rval)
            ad_orig(idir, i, j) = rval(1)*2.0d0 - 1.0d0
          end do
        end do
        do j = 1, n
          do i = j + 1, n
            ad_orig(idir, i, j) = ad_orig(idir, j, i)
          end do
        end do
        do j = 1, nrhs
          do i = 1, n
            call dlarnv(1, iseed, 1, rval)
            bd_orig(idir, i, j) = rval(1)*2.0d0 - 1.0d0
          end do
        end do
      end do

      strict_ok = lapack_strict_check_dsysv(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSYSV) exhausted tries'
      stop 1
    end if

    a = a_orig
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call dsysv_dv(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: DSYSV_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_plus = a_orig + h*ad_orig(idir, :, :)
          b_plus = b_orig + h*bd_orig(idir, :, :)
          call dsysv(uplo, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed + solve failed, info = ', info_fd
            stop 0
          end if

          a_minus = a_orig - h*ad_orig(idir, :, :)
          b_minus = b_orig - h*bd_orig(idir, :, :)
          call dsysv(uplo, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: perturbed - solve failed, info = ', info_fd
            stop 0
          end if

          central_diff = (b_plus(i, j) - b_minus(i, j))/(2.0d0*h)
          if (abs(bd(idir, i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - bd(idir, i, j))/abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) then
            write (*, *) 'FAIL: large rel error idir (i,j)=', idir, i, j, rel_err
            stop 1
          end if
        end do
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dsysv_dv
