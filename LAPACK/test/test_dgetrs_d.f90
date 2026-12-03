! Test DGETRS_D vs central FD (primal: DGETRF + DGETRS; TRANS='N' and 'T').
program test_dgetrs_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  double precision, parameter :: h = 1.0d-6

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, itrans
  character(len=1) :: trans
  integer :: ipiv(n), iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  double precision :: a_orig(lda, n), b_orig(ldb, nrhs)
  double precision :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  double precision :: max_err, rel_err, central_diff

  external :: dgetrf, dgetrs, dgetrs_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGETRS_D (forward, fixed pivots)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    iseed = (/3603, MOD(207+(42 + strict_try - 1)*7, 4096), MOD(794+(42 + strict_try - 1)*13, 4096), 2*MOD(1051+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a_orig(i, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        bd_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    strict_ok = lapack_strict_check_dgesv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check exhausted tries'
    stop 1
  end if

  a = a_orig
  call dgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'ERROR: DGETRF info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do itrans = 1, 2
    if (itrans == 1) then
      trans = 'N'
    else
      trans = 'T'
    end if

    b = b_orig
    call dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DGETRS info = ', info, ' trans=', trans
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call dgetrs_d(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DGETRS_D returned info = ', info, ' trans=', trans
      stop 1
    end if

    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        call dgetrf(n, n, a_plus, lda, ipiv, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed + DGETRF failed, info = ', info_fd
          stop 0
        end if
        call dgetrs(trans, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed + DGETRS failed, info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        call dgetrf(n, n, a_minus, lda, ipiv, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed - DGETRF failed, info = ', info_fd
          stop 0
        end if
        call dgetrs(trans, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: perturbed - DGETRS failed, info = ', info_fd
          stop 0
        end if

        x_plus = b_plus
        x_minus = b_minus
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: trans=', trans, ' (i,j)=', i, j, ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dgetrs_d
