! Test ZSPSV_D vs central FD (complex symmetric packed, UPLO='L').
program test_zspsv_d
  use lapack_linear_test_helpers, only: lapack_strict_check_zspsv
  implicit none

  integer, parameter :: n = 5, nrhs = 2, ldb = n
  integer, parameter :: npack = n * (n + 1) / 2
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double complex :: ap_temp(n*(n+1)/2)
  double complex :: dap_temp(n*(n+1)/2)

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, kk
  integer :: ipiv(n), seed_array(33)
  double precision :: rr, ri
  complex*16 :: ap(npack), dap(npack)
  complex*16 :: ap_orig(npack), dap_orig(npack)
  complex*16 :: b(ldb, nrhs), bd(ldb, nrhs)
  complex*16 :: b_orig(ldb, nrhs), bd_orig(ldb, nrhs)
  complex*16 :: ap_plus(npack), ap_minus(npack)
  complex*16 :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  complex*16 :: central_diff
  double precision :: max_err, rel_err
  double precision, parameter :: fail_tol = 3.0d-2

  external :: zspsv, zspsv_d

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      seed_array = 42 + strict_try - 1
      call random_seed(put=seed_array)

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          if (i == j) then
            if (mod(j, 2) == 0) then
              ap_orig(kk) = cmplx(-2.5d0 * dble(n), 0.0d0, 8)
            else
              ap_orig(kk) = cmplx(2.5d0 * dble(n), 0.0d0, 8)
            end if
          else
            call random_number(rr); call random_number(ri)
            ap_orig(kk) = cmplx((rr * 2.0d0 - 1.0d0) * 0.25d0, (ri * 2.0d0 - 1.0d0) * 0.25d0, 8)
          end if
        end do
      end do

      kk = 0
      do j = 1, n
        do i = j, n
          kk = kk + 1
          call random_number(rr); call random_number(ri)
          if (i == j) then
            dap_orig(kk) = cmplx((rr * 2.0d0 - 1.0d0) * 0.08d0, 0.0d0, 8)
          else
            dap_orig(kk) = cmplx((rr * 2.0d0 - 1.0d0) * 0.08d0, (ri * 2.0d0 - 1.0d0) * 0.08d0, 8)
          end if
        end do
      end do

      do j = 1, nrhs
        do i = 1, n
          call random_number(rr); call random_number(ri)
          b_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
          call random_number(rr); call random_number(ri)
          bd_orig(i, j) = cmplx(rr * 2.0d0 - 1.0d0, ri * 2.0d0 - 1.0d0, 8)
        end do
      end do

    ! Convert packed storage from L to U format if needed
    if (uplo == 'U') then
      ap_temp = ap_orig
      ap_orig = (0.0d0,0.0d0)
      do j = 1, n
        do i = 1, j
          ap_orig(i + j*(j-1)/2) = ap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
      dap_temp = dap_orig
      dap_orig = (0.0d0,0.0d0)
      do j = 1, n
        do i = 1, j
          dap_orig(i + j*(j-1)/2) = dap_temp(j + (2*n-i)*(i-1)/2)
        end do
      end do
    end if

      strict_ok = lapack_strict_check_zspsv(uplo, n, ap_orig)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) stop 1

    ap = ap_orig
    b = b_orig
    dap = dap_orig
    bd = bd_orig
    call zspsv_d(uplo, n, nrhs, ap, dap, ipiv, b, bd, ldb, info)
    if (info /= 0) stop 1

    max_err = 0.0d0
    do j = 1, nrhs
      do i = 1, n
        ap_plus = ap_orig + h * dap_orig
        b_plus = b_orig + h * bd_orig
        call zspsv(uplo, n, nrhs, ap_plus, ipiv, b_plus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        ap_minus = ap_orig - h * dap_orig
        b_minus = b_orig - h * bd_orig
        call zspsv(uplo, n, nrhs, ap_minus, ipiv, b_minus, ldb, info_fd)
        if (info_fd /= 0) stop 0

        central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0d0 * h)
        if (abs(bd(i, j)) > 1.0d-10) then
          rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
        else
          rel_err = abs(central_diff - bd(i, j))
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > fail_tol) stop 1
      end do
    end do
  end do  ! uplo loop


  write (*, '(1x,a,es12.4)') 'Max rel err: ', max_err

end program test_zspsv_d
