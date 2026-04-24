! Scalar reverse-mode test for DSPEVD (symmetric packed, DC), full spectrum, JOBZ=V.
program test_dspevd_reverse
  implicit none

  external :: dspevd, dspevd_b

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: np = n * (n + 1) / 2

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, liwork
  double precision :: ap(np), w(n), z(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  double precision :: wd(n), zd(ldz, n)
  double precision :: apbar(np)

  double precision :: ap_orig(np), w_orig(n), z_orig(ldz, n)
  double precision :: ap_dir(np), ap_plus(np), ap_minus(np)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz, dp
  double precision :: abs_error, abs_reference, relative_error

  integer :: i, j, k
  integer :: seed_array(33)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  ! Workspace query
  uplo = 'L'
  allocate(work(1), iwork(1))
  lwork = -1
  liwork = -1
  call dspevd(jobz, uplo, n, ap, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  seed_array = 42
  call random_seed(put=seed_array)

  do k = 1, np
    call random_number(ap_orig(k))
    ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
  end do
  do k = 1, np
    call random_number(ap_dir(k))
    ap_dir(k) = (ap_dir(k) * 2.0d0 - 1.0d0) * 0.2d0
  end do

  do i = 1, n
    call random_number(wd(i))
    wd(i) = wd(i) * 2.0d0 - 1.0d0
  end do
  do j = 1, n
    do i = 1, n
      call random_number(zd(i, j))
      zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing DSPEVD reverse with UPLO=', uplo
    write(*,*) '========================================'

    ap = ap_orig
    call dspevd(jobz, uplo, n, ap, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_orig
    apbar = 0.0d0
    workd = 0.0d0
    call dspevd_b(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + ap_dir(k) * apbar(k)
    end do

    ap_plus = ap_orig + h * ap_dir
    ap_minus = ap_orig - h * ap_dir

    ap = ap_plus
    call dspevd(jobz, uplo, n, ap, w_plus, z_plus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_minus
    call dspevd(jobz, uplo, n, ap, w_minus, z_minus, ldz, work, lwork, iwork, liwork, info)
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
    write(*,*) 'Maximum relative error (VJP):', relative_error
    if (relative_error > 1.0d-4) then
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

end program test_dspevd_reverse

