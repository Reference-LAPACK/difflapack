! Test ZPOSVX_D vs central FD (FACT='N', HPD, UPLO='L').
program test_zposvx_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zposvx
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
  integer :: seed_array(33)
  double precision :: rr, ri
  complex*16 :: a(lda, n), af(ldaf, n), b(ldb, nrhs), x(ldx, nrhs)
  complex*16 :: ad(lda, n), bd(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  double precision :: s(n), rwork(2 * n), ferr(nrhs), berr(nrhs), rcond
  complex*16 :: work(3 * n)
  character(len=1) :: equed
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: af_w(ldaf, n), x_plus(ldx, nrhs), x_minus(ldx, nrhs)
  double precision :: max_err, rel_err
  complex*16 :: central_diff

  external :: zposvx, zposvx_d

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write (*, '(1x,a)') '========================================'
    write (*, '(1x,a)') 'Testing ZPOSVX_D (forward)'
    write (*, '(1x,a)') '========================================'

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      seed_array = 42 + strict_try - 1
      call random_seed(put=seed_array)

      do j = 1, n
        do i = 1, j
          if (i == j) then
            call random_number(rr)
            a_orig(i, j) = cmplx(dble(n) + rr, 0.0d0, 8)
          else
            call random_number(rr); call random_number(ri)
            a_orig(i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.3d0, (ri * 2.0d0 - 1.0d0) * 0.3d0, 8)
          end if
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          a_orig(i, j) = dconjg(a_orig(j, i))
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          b_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do

      do j = 1, n
        do i = 1, j
          if (i == j) then
            call random_number(rr)
            ad_orig(i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.1d0, 0.0d0, 8)
          else
            call random_number(rr); call random_number(ri)
            ad_orig(i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.1d0, (ri * 2.0d0 - 1.0d0) * 0.1d0, 8)
          end if
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(i, j) = dconjg(ad_orig(j, i))
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          bd_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do

      strict_ok = lapack_strict_check_zposvx(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (ZPOSVX) exhausted tries'
      stop 1
    end if

    a = a_orig
    af = (0.0d0, 0.0d0)
    b = b_orig
    equed = 'N'
    call zposvx(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'ERROR: ZPOSVX returned info = ', info
      stop 1
    end if

    ad = ad_orig
    bd = bd_orig
    call zposvx_d(uplo, n, nrhs, ad, lda, af, ldaf, x, ldx, bd, ldb, info)
    if (info /= 0) then
      write (*, *) 'ERROR: ZPOSVX_D returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        af_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zposvx(fact, uplo, n, nrhs, a_plus, lda, af_w, ldaf, equed, s, b_plus, ldb, x_plus, ldx, rcond, ferr, berr, work, &
            rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZPOSVX (+h) info = ', info_fd
          stop 0
        end if

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        af_w = (0.0d0, 0.0d0)
        equed = 'N'
        call zposvx(fact, uplo, n, nrhs, a_minus, lda, af_w, ldaf, equed, s, b_minus, ldb, x_minus, ldx, rcond, ferr, berr, &
            work, rwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZPOSVX (-h) info = ', info_fd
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
end program test_zposvx_d
