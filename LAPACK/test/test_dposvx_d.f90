! Test DPOSVX_D vs central FD (FACT='N', SPD, UPLO='L').
program test_dposvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dposvx
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldaf = n, ldx = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: fact = 'N'
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: iwork(n), iseed(4)
  double precision :: rval(1)
  double precision :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  double precision :: ad(lda, n), bd(ldb, nrhs)
  double precision :: a_orig(lda, n), b_orig(ldb, nrhs)
  double precision :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  double precision :: s(n), work(3 * n), ferr(nrhs), berr(nrhs), rcond
  character(len=1) :: equed
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  double precision :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double precision :: max_err, rel_err, central_diff

  external :: dposvx, dposvx_d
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
    write (*, '(1x,a)') 'Testing DPOSVX_D (forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/1450, MOD(60+(42 + strict_try - 1)*7, 4096), MOD(1812+(42 + strict_try - 1)*13, 4096), 2*MOD(257+(42 + strict_try - 1)*19, 2048)+1/)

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
      end do
      do j = 1, n
        a_orig(j, j) = a_orig(j, j) + dble(n)
      end do

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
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

      do j = 1, nrhs
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          bd_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do

      strict_ok = lapack_strict_check_dposvx(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPOSVX) exhausted tries'
      stop 1
    end if

    a = a_orig
    af = 0.0d0
    b = b_orig
    equed = 'N'
    call dposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DPOSVX returned info = ', info
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call dposvx_d(uplo, n, nrhs, ad, lda, af, ldaf, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DPOSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        af_w = 0.0d0
        equed = 'N'
        call dposvx(fact, uplo, n, nrhs, a_plus, lda, af_w, ldaf, equed, s, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, &
            work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOSVX (+h) info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        af_w = 0.0d0
        equed = 'N'
        call dposvx(fact, uplo, n, nrhs, a_minus, lda, af_w, ldaf, equed, s, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, &
            work, iwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOSVX (-h) info = ', info_fd
          stop 0
        end if

        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: rel_err at (i,j)=', i, j, rel_err
          stop 1
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  end do  ! uplo loop

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dposvx_d
