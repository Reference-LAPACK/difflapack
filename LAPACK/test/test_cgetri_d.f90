! Test CGETRI_D vs central FD on inv(A) (factor + invert + Giles pushforward).
program test_cgetri_d
  use lapack_linear_test_helpers, only: lapack_strict_check_cgetri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(10 * n, n * n)
  real, parameter :: h = 1.0e-3

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: ipiv(n), ipiv_fd(n), seed_array(33)
  real :: rr, ri
  complex :: a(lda, n), ad(lda, n)
  complex :: a_orig(lda, n), ad_orig(lda, n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: inv_plus(lda, n), inv_minus(lda, n)
  complex :: work(lwork)
  real :: max_err, rel_err
  complex :: central_diff

  external :: cgetrf, cgetri, cgetri_d

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGETRI_D (forward inverse tangent)'
  write (*, '(1x,a)') '========================================'

  strict_ok = .false.
  do strict_try = 1, strict_mat_max_try
    seed_array = 42 + strict_try - 1
    call random_seed(put=seed_array)

    do j = 1, n
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        a_orig(i, j) = cmplx((rr * 2.0e0 - 1.0e0) * 0.3e0, (ri * 2.0e0 - 1.0e0) * 0.3e0, 4)
      end do
      a_orig(j, j) = a_orig(j, j) + cmplx(real(n), 0.0e0, 4)
    end do

    do j = 1, n
      do i = 1, n
        call random_number(rr)
        call random_number(ri)
        ad_orig(i, j) = cmplx(rr * 2.0e0 - 1.0e0, ri * 2.0e0 - 1.0e0, 4)
      end do
    end do

    strict_ok = lapack_strict_check_cgetri(n, a_orig, lda)
    if (strict_ok) exit
  end do
  if (.not. strict_ok) then
    write (*, *) 'FAIL: strict matrix check (CGETRI) exhausted tries'
    stop 1
  end if

  a = a_orig
  ad = ad_orig
  call cgetrf(n, n, a, lda, ipiv, info)
  if (info /= 0) then
    write (*, *) 'SKIP: CGETRF failed'
    stop 0
  end if
  call cgetri_d(n, a, ad, lda, ipiv, work, lwork, info)
  if (info /= 0) then
    write (*, *) 'ERROR: CGETRI_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0
  do j = 1, n
    do i = 1, n
      a_plus = a_orig + h * ad_orig
      call cgetrf(n, n, a_plus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CGETRF (+h) failed'
        stop 0
      end if
      call cgetri(n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CGETRI (+h) failed'
        stop 0
      end if
      inv_plus = a_plus

      a_minus = a_orig - h * ad_orig
      call cgetrf(n, n, a_minus, lda, ipiv_fd, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CGETRF (-h) failed'
        stop 0
      end if
      call cgetri(n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CGETRI (-h) failed'
        stop 0
      end if
      inv_minus = a_minus

      central_diff = (inv_plus(i, j) - inv_minus(i, j)) / (2.0e0 * h)
      if (abs(ad(i, j)) > 1.0e-10) then
        rel_err = abs(central_diff - ad(i, j)) / abs(ad(i, j))
      else
        rel_err = abs(central_diff - ad(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 2.0e-1) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (d inv): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_cgetri_d
