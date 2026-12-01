! Vector forward test for ZSYSV_DV vs central FD.
program test_zsysv_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zsysv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, lda = n, ldb = n, ndir = 2
  integer, parameter :: lwork = max(1, 100 * n)
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, idir
  integer :: ipiv(n), seed_array(33)
  double precision :: rr, ri
  complex*16 :: work(lwork)

  complex*16 :: a(lda, n), b(ldb, nrhs)
  complex*16 :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex*16 :: ad(ndir, lda, n), ad_orig(ndir, lda, n)
  complex*16 :: bd(ndir, ldb, nrhs), bd_orig(ndir, ldb, nrhs)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: rel_err, max_err

  external :: zsysv, zsysv_dv

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    ! Make a_orig fully symmetric (fill both triangles)
    do j = 1, n
      do i = j + 1, n
        a_orig(j, i) = a_orig(i, j)
      end do
    end do

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      seed_array = 42 + strict_try - 1
      call random_seed(put=seed_array)

      do j = 1, n
        do i = j, n
          if (i == j) then
            if (mod(j, 2) == 0) then
              a_orig(i, j) = cmplx(-2.5d0 * dble(n), 0.0d0, 8)
            else
              a_orig(i, j) = cmplx(2.5d0 * dble(n), 0.0d0, 8)
            end if
          else
            call random_number(rr); call random_number(ri)
            a_orig(i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.25d0, (ri * 2.0d0 - 1.0d0) * 0.25d0, 8)
          end if
        end do
      end do
      do j = 1, n
        do i = 1, j - 1
          a_orig(i, j) = a_orig(j, i)
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          b_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do

      do idir = 1, ndir
        do j = 1, n
          do i = j, n
            if (i == j) then
              call random_number(rr)
              ad_orig(idir, i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.08d0, 0.0d0, 8)
            else
              call random_number(rr); call random_number(ri)
              ad_orig(idir, i, j) = cmplx((rr * 2.0d0 - 1.0d0) * 0.08d0, (ri * 2.0d0 - 1.0d0) * 0.08d0, 8)
            end if
          end do
        end do
        do j = 1, n
          do i = 1, j - 1
            ad_orig(idir, i, j) = ad_orig(idir, j, i)
          end do
        end do
        do j = 1, nrhs
          do i = 1, n
            call random_number(rr); call random_number(ri)
            bd_orig(idir, i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
          end do
        end do
      end do

      strict_ok = lapack_strict_check_zsysv(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    a = a_orig
    b = b_orig
    ad = ad_orig
    bd = bd_orig
    call zsysv_dv(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
    if (info /= 0) stop 1

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, nrhs
        do i = 1, n
          a_plus = a_orig + h * ad_orig(idir, :, :)
          b_plus = b_orig + h * bd_orig(idir, :, :)
          call zsysv(uplo, n, nrhs, a_plus, lda, ipiv, b_plus, ldb, work, lwork, info_fd)
          if (info_fd /= 0) stop 0

          a_minus = a_orig - h * ad_orig(idir, :, :)
          b_minus = b_orig - h * bd_orig(idir, :, :)
          call zsysv(uplo, n, nrhs, a_minus, lda, ipiv, b_minus, ldb, work, lwork, info_fd)
          if (info_fd /= 0) stop 0

          central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
          if (abs(bd(idir, i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - bd(idir, i, j)) / abs(bd(idir, i, j))
          else
            rel_err = abs(central_diff - bd(idir, i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) stop 1
        end do
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zsysv_dv
