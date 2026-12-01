! Test ZPOSV_D vs central FD (Hermitian SPD A).
program test_zposv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zposv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j
  integer :: seed_array(33)
  double precision :: rr, ri
  complex*16 :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: x_plus(ldb, nrhs), x_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: max_err, rel_err

  external :: zposv, zposv_d

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      seed_array = 42 + strict_try - 1
      call random_seed(put=seed_array)

      ! Hermitian SPD A: fill lower with random complex, mirror with conjugate transpose,
      ! and add positive diagonal shift.
      do j = 1, n
        do i = j, n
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
        do i = 1, j - 1
          a_orig(i, j) = dconjg(a_orig(j, i))
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          b_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do

      ! Hermitian tangent dA.
      do j = 1, n
        do i = j, n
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
        do i = 1, j - 1
          ad_orig(i, j) = dconjg(ad_orig(j, i))
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          bd_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do

      strict_ok = lapack_strict_check_zposv(n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call zposv_d(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info)
    if (info /= 0) stop 1

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        a_plus = a_orig + h * ad_orig
        b_plus = b_orig + h * bd_orig
        call zposv(uplo, n, nrhs, a_plus, lda, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        a_minus = a_orig - h * ad_orig
        b_minus = b_orig - h * bd_orig
        call zposv(uplo, n, nrhs, a_minus, lda, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        x_plus = b_plus
        x_minus = b_minus
        central_diff = (x_plus(i, j) - x_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) stop 1
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zposv_d

