! Test DPOTRF_D vs central FD on packed Cholesky factors.
program test_dpotrf_d
  use lapack_linear_test_helpers, only: lapack_strict_check_dposv
  implicit none

  integer, parameter :: n = 5, lda = n
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: seed_array(33)
  double precision :: rval
  double precision :: a(lda, n), ad(lda, n)
  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: f_plus(lda, n), f_minus(lda, n)
  double precision :: max_err, rel_err, central_diff

  external :: dpotrf, dpotrf_d

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPOTRF_D (forward Cholesky tangent)'
  write (*, '(1x,a)') '========================================'

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      seed_array = 42 + strict_try - 1
      call random_seed(put=seed_array)

    do j = 1, n
      do i = 1, j
        call random_number(rval)
        a_orig(i, j) = (rval * 2.0d0 - 1.0d0) * 0.3d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        a_orig(i, j) = a_orig(j, i)
      end do
      a_orig(j, j) = a_orig(j, j) + dble(n)
    end do

    do j = 1, n
      do i = 1, j
        call random_number(rval)
        ad_orig(i, j) = rval * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, n
      do i = j + 1, n
        ad_orig(i, j) = ad_orig(j, i)
      end do
    end do

      strict_ok = lapack_strict_check_dposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DPOTRF) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    ad = ad_orig
    call dpotrf_d(uplo, n, a, ad, lda, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DPOTRF_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    ! Only entries in the stored triangle are defined by DPOTRF.
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
      a_plus = a_orig + h * ad_orig
      call dpotrf(uplo, n, a_plus, lda, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DPOTRF (+h) failed'
        stop 0
      end if
      f_plus = a_plus

      a_minus = a_orig - h * ad_orig
      call dpotrf(uplo, n, a_minus, lda, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: DPOTRF (-h) failed'
        stop 0
      end if
      f_minus = a_minus

      central_diff = (f_plus(i, j) - f_minus(i, j)) / (2.0d0 * h)
      if (abs(ad(i, j)) > 1.0d-10) then
        rel_err = abs(central_diff - ad(i, j)) / abs(ad(i, j))
      else
        rel_err = abs(central_diff - ad(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 5.0d-3) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
        end do
      else
        do i = 1, j
          a_plus = a_orig + h * ad_orig
          call dpotrf(uplo, n, a_plus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRF (+h) failed'
            stop 0
          end if
          f_plus = a_plus

          a_minus = a_orig - h * ad_orig
          call dpotrf(uplo, n, a_minus, lda, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DPOTRF (-h) failed'
            stop 0
          end if
          f_minus = a_minus

          central_diff = (f_plus(i, j) - f_minus(i, j)) / (2.0d0 * h)
          if (abs(ad(i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - ad(i, j)) / abs(ad(i, j))
          else
            rel_err = abs(central_diff - ad(i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) then
            write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
            stop 1
          end if
        end do
      end if
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (dFactor): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpotrf_d

