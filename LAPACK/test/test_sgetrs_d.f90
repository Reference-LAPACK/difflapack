! Test SGETRS_D vs central FD (primal: SGETRF + SGETRS; TRANS='N' and 'T').
program test_sgetrs_d
  use lapack_linear_test_helpers, only: lapack_strict_check_sgesv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  real, parameter :: h = 1.0e-4

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, itrans
  character(len=1) :: trans
  integer :: ipiv(n), seed_array(33)
  real :: rval
  real :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  real :: a_orig(lda, n), b_orig(ldb, nrhs)
  real :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  real :: a_plus(lda, n), a_minus(lda, n)
  real :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  real :: max_err, rel_err, central_diff, rel_tol

  external :: sgetrf, sgetrs, sgetrs_d

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing SGETRS_D (forward, fixed pivots)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)

    do j = 1, n
      do i = 1, n
        call random_number(rval)
        a_orig(i, j) = (rval * 2.0e0 - 1.0e0) * 0.3d0
      end do
      a_orig(j, j) = a_orig(j, j) + real(n)
    end do

    do j = 1, nrhs
      do i = 1, n
        call random_number(rval)
        b_orig(i, j) = rval * 2.0e0 - 1.0e0
      end do
    end do

    do j = 1, n
      do i = 1, n
        call random_number(rval)
        ad_orig(i, j) = rval * 2.0e0 - 1.0e0
      end do
    end do

    do j = 1, nrhs
      do i = 1, n
        call random_number(rval)
        bd_orig(i, j) = rval * 2.0e0 - 1.0e0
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
    call sgetrs_d(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: SGETRS_D returned info = ', info, ' trans=', trans
      stop 1
    end if

    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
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

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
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

        x_plus = b_plus
        x_minus = b_minus
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0e0 * h)
        if (abs(bd(i, j)) > 1.0e-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > rel_tol) then
          write (*, *) 'FAIL: trans=', trans, ' (i,j)=', i, j, ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_sgetrs_d
