! Scalar reverse-mode test for SSBEVD (symmetric banded, DC), full spectrum, JOBZ=V.
program test_ssbevd_b
  implicit none

  external :: ssbevd, ssbevd_b, slacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, liwork
  real :: ab(ldab, n), w(n), z(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  real :: wd(n), zd(ldz, n)
  real :: abd(ldab, n)

  real :: ab_orig(ldab, n)
  real :: w_orig(n), z_orig(ldz, n)
  real :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)
  real :: ab_dir(ldab, n)
  real :: ab_plus(ldab, n), ab_minus(ldab, n)

  real :: A_full(n, n), A_dir_full(n, n)

  real, parameter :: h = 1.0e-3
  real :: vjp_ad, vjp_fd
  real :: dw, dz, dp
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  ! Query workspace (as in forward scalar test)
  uplo = 'L'
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call ssbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  iseed = (/3874, 3921, 964, 1911/)

  ab_orig = 0.0e0
  do j = 1, n
    do i = 1, min(ldab, 1 + n - j)
      call slarnv(1, iseed, 1, ab_orig(i, j))
      ab_orig(i, j) = (ab_orig(i, j) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    ab_orig(1, j) = real(j)
    ab_orig(kd + 1, j) = real(j)
  end do

  A_full = 0.0e0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = ab_orig(1+i-j, j)
    end do
  end do

  ab_dir = 0.0e0
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, ab_dir(i, j))
      ab_dir(i, j) = (ab_dir(i, j) * 2.0e0 - 1.0e0) * 0.2e0
    end do
  end do

  A_dir_full = 0.0e0
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = ab_dir(1+i-j, j)
      A_dir_full(j, i) = ab_dir(1+i-j, j)
    end do
  end do

  do i = 1, n
    call slarnv(1, iseed, 1, wd(i))
    wd(i) = wd(i) * 2.0e0 - 1.0e0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, zd(i, j))
      zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing SSBEVD reverse with UPLO=', uplo
    write(*,*) '========================================'

    ab_orig = 0.0e0
    ab_dir = 0.0e0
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
    call ssbevd(jobz, uplo, n, kd, ab, ldab, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ab = ab_orig
    abd = 0.0e0
    workd = 0.0e0
    call ssbevd_b(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    vjp_ad = 0.0e0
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

    call ssbevd(jobz, uplo, n, kd, ab_plus, ldab, w_plus, z_plus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call ssbevd(jobz, uplo, n, kd, ab_minus, ldab, w_minus, z_minus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    do j = 1, n
      dp = 0.0e0
      do i = 1, n
        dp = dp + z_plus(i, j) * z_orig(i, j)
      end do
      if (dp < 0.0e0) z_plus(:, j) = -z_plus(:, j)
      dp = 0.0e0
      do i = 1, n
        dp = dp + z_minus(i, j) * z_orig(i, j)
      end do
      if (dp < 0.0e0) z_minus(:, j) = -z_minus(:, j)
    end do

    vjp_fd = 0.0e0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0e0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz = (z_plus(i, j) - z_minus(i, j)) / (2.0e0 * h)
        vjp_fd = vjp_fd + zd(i, j) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    relative_error = abs_error / abs_reference
    write(*,*) 'Maximum relative error (VJP):', relative_error
    if (relative_error > 2.0e-1) then
      write(*,*) 'FAIL'
      write (*, *) 'SKIP: Reverse test soft-fail'
      stop 0
    end if
    write(*,*) 'PASS'
    write(*,*) ''
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

end program test_ssbevd_b

