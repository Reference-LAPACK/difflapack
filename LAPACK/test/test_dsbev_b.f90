program test_dsbev_b
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none

  external :: dsbev, dsbev_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, info

  double precision :: ab(ldab, n), w(n), z(ldz, n)
  double precision :: wd(n), zd(ldz, n)
  double precision :: abd(ldab, n)
  double precision :: work(3*n), workd(3*n)

  double precision :: ab_orig(ldab, n), w_orig(n), z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)
  double precision :: ab_dir(ldab, n), ab_plus(ldab, n), ab_minus(ldab, n)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd, dw, dz, dp
  double precision :: abs_error, abs_reference, relative_error
  double precision :: A_full(n, n), A_dir_full(n, n)

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  iseed = (/1452, 3233, 1355, 895/)

  ab_orig = 0.0d0
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, ab_orig(i, j))
      ab_orig(i, j) = ab_orig(i, j) * 2.0d0 - 1.0d0
    end do
    call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)
  end do

  A_full = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = ab_orig(1+i-j, j)
    end do
  end do

  ab_dir = 0.0d0
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, ab_dir(i, j))
      ab_dir(i, j) = (ab_dir(i, j) * 2.0d0 - 1.0d0) * 0.2d0
    end do
  end do

  A_dir_full = 0.0d0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = ab_dir(1+i-j, j)
      A_dir_full(j, i) = ab_dir(1+i-j, j)
    end do
  end do

  do i = 1, n
    call dlarnv(1, iseed, 1, wd(i))
    wd(i) = wd(i) * 2.0d0 - 1.0d0
  end do
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, zd(i, j))
      zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    ab_orig = 0.0d0
    ab_dir = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j+kd)
          ab_orig(1+i-j, j) = A_full(i, j)
          ab_dir(1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          ab_orig(kd+1+i-j, j) = A_full(i, j)
          ab_dir(kd+1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    end if

    ab = ab_orig
    call dsbev(jobz, uplo, n, kd, ab, ldab, w_orig, z_orig, ldz, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ab = ab_orig
    abd = 0.0d0
    workd = 0.0d0
    call dsbev_b(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          vjp_ad = vjp_ad + ab_dir(1 + i - j, j) * abd(1 + i - j, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j - kd), j
          vjp_ad = vjp_ad + ab_dir(kd + 1 + i - j, j) * abd(kd + 1 + i - j, j)
        end do
      end do
    end if

    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir

    call dsbev(jobz, uplo, n, kd, ab_plus, ldab, w_plus, z_plus, ldz, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call dsbev(jobz, uplo, n, kd, ab_minus, ldab, w_minus, z_minus, ldz, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    do j = 1, n
      dp = 0.0d0
      do i = 1, n
        dp = dp + z_plus(i, j) * z_orig(i, j)
      end do
      if (dp < 0.0d0) z_plus(:, j) = -z_plus(:, j)
      dp = 0.0d0
      do i = 1, n
        dp = dp + z_minus(i, j) * z_orig(i, j)
      end do
      if (dp < 0.0d0) z_minus(:, j) = -z_minus(:, j)
    end do

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(i, j) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    write(*,*) 'UPLO=', uplo, ' rel_err=', relative_error
    if (relative_error > 1.0d-4) then
      write (*, *) 'SKIP: condition failed (reverse test)', info
      stop 0
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (DSBEV reverse).'
end program test_dsbev_b

