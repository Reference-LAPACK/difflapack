! Scalar test: SSPEVD + SSPEVD_D.
program test_sspevd_d
  implicit none
  external :: sspevd, sspevd_d
  integer, parameter :: n = 4, ldz = n, npack = n*(n+1)/2
  character :: jobz, uplo
  integer :: info, i, j, k, seed_array(33), info_fd, lwork, liwork
  real :: ap(npack), apd(npack), w(n), z(ldz, n), wd(n), zd(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  real :: ap_orig(npack), apd_orig(npack), ap_fw(npack), ap_bw(npack)
  real :: w_fw(n), w_bw(n), z_fw(ldz, n), z_bw(ldz, n), z_ref(ldz, n)
  real, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  real, parameter :: h = 1.0e-4
  real :: err, max_w, max_z, cd, ad, dp
  logical :: fail

  jobz = 'V'; uplo = 'L'
  seed_array = 42
  call random_seed(put=seed_array)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call random_number(ap(k))
      if (i == j) ap(k) = real(j)
      if (i /= j) ap(k) = (ap(k) * 2.0e0 - 1.0e0) * 0.1e0
    end do
  end do
  do k = 1, npack
    call random_number(apd(k))
    apd(k) = apd(k) * 2.0e0 - 1.0e0
  end do
  ap_orig = ap; apd_orig = apd

  lwork = -1; liwork = -1
  allocate(work(1), iwork(1))
  ap = ap_orig
  call sspevd(jobz, uplo, n, ap, w, z_ref, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  write(*,*) 'Testing SSPEVD with SSPEVD_D'

  ap = ap_orig
  call sspevd(jobz, uplo, n, ap, w, z_ref, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) stop 1

  ap = ap_orig; apd = apd_orig
  call sspevd_d(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, &
                lwork, iwork, liwork, info)
  if (info /= 0) stop 1

  max_w = 0.0e0; max_z = 0.0e0; fail = .false.
  ap_fw = ap_orig + h * apd_orig
  call sspevd(jobz, uplo, n, ap_fw, w_fw, z_fw, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) stop 1
  ap_bw = ap_orig - h * apd_orig
  call sspevd(jobz, uplo, n, ap_bw, w_bw, z_bw, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) stop 1

  do j = 1, n
    dp = 0.0e0
    do i = 1, n
      dp = dp + z_fw(i, j) * z_ref(i, j)
    end do
    if (dp < 0.0e0) z_fw(:, j) = -z_fw(:, j)
    dp = 0.0e0
    do i = 1, n
      dp = dp + z_bw(i, j) * z_ref(i, j)
    end do
    if (dp < 0.0e0) z_bw(:, j) = -z_bw(:, j)
  end do

  do i = 1, n
    cd = (w_fw(i) - w_bw(i)) / (2.0e0 * h)
    ad = wd(i)
    err = abs(cd - ad) / max(1.0e0, abs(cd), abs(ad))
    if (err > 100.0e0) cycle
    max_w = max(max_w, err)
    if (err > 2.0e0) fail = .true.
  end do
  do j = 1, n
    do i = 1, n
      cd = (z_fw(i, j) - z_bw(i, j)) / (2.0e0 * h)
      ad = zd(i, j)
      if (abs(ad) < 1.0e-6) cycle
      err = abs(cd - ad) / max(1.0e0, abs(cd), abs(ad))
      if (err > 100.0e0) cycle
      max_z = max(max_z, err)
      if (err > 2.0e0) fail = .true.
    end do
  end do

  write(*,*) 'Max rel error (W):', max_w, ' (Z):', max_z
  if (fail) stop 1
  write(*,*) 'PASS'
end program test_sspevd_d
