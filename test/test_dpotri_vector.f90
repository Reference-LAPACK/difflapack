! Vector forward test: DPOTRI_DV vs central FD.
program test_dpotri_vector
  use lapack_linear_test_helpers, only: lapack_strict_check_dposv
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  double precision, parameter :: h = 1.0d-6
  character(len=1), parameter :: uplo = 'L'

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: seed_array(33)
  double precision :: rval
  double precision :: a(lda, n), ad(ndir, lda, n)
  double precision :: a_orig(lda, n), ad_orig(ndir, lda, n)
  double precision :: a_plus(lda, n), a_minus(lda, n)
  double precision :: y_plus(lda, n), y_minus(lda, n)
  double precision :: rel_err, max_err, central_diff

  external :: dpotrf, dpotri, dpotri_dv

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DPOTRI_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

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

    do idir = 1, ndir
      do j = 1, n
        do i = 1, j
          call random_number(rval)
          ad_orig(idir, i, j) = rval * 2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(idir, i, j) = ad_orig(idir, j, i)
        end do
      end do
    end do

    strict_ok = lapack_strict_check_dposv(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (DPOTRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call dpotrf(uplo, n, a, lda, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DPOTRF failed'
    stop 0
  end if
  call dpotri_dv(uplo, n, a, ad, lda, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DPOTRI_DV returned info = ', info
    stop 1
  end if

  max_err = 0.0d0
  do idir = 1, ndir
    ! Only entries in the stored triangle are defined by DPOTRI when UPLO='L'.
    do j = 1, n
      do i = j, n
        a_plus = a_orig + h * ad_orig(idir, :, :)
        call dpotrf(uplo, n, a_plus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOTRF (+h) failed'
          stop 0
        end if
        call dpotri(uplo, n, a_plus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOTRI (+h) failed'
          stop 0
        end if
        y_plus = a_plus

        a_minus = a_orig - h * ad_orig(idir, :, :)
        call dpotrf(uplo, n, a_minus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOTRF (-h) failed'
          stop 0
        end if
        call dpotri(uplo, n, a_minus, lda, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: DPOTRI (-h) failed'
          stop 0
        end if
        y_minus = a_minus

        central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0d0 * h)
        if (abs(ad(idir, i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - ad(idir, i, j)) / abs(ad(idir, i, j))
        else
          rel_err = abs(central_diff - ad(idir, i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
          write (*, *) 'FAIL: large rel error (idir,i,j)=', idir, i, j, ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (vector dInv): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dpotri_vector

