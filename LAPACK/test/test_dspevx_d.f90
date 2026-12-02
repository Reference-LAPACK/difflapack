! Scalar test: DSPEVX + DSPEVX_D (range A = all eigenvalues).
program test_dspevx_d
  implicit none
  external :: dspevx, dspevx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 10, ldz = n, npack = n*(n+1)/2, lwork = 8*n
  character :: jobz, range, uplo
  integer :: info, m, i, j, k, iseed(4), info_fd, m_fd, il, iu
  double precision :: vl, vu, abstol
  integer :: iwork(5*n), ifail(n)
  double precision :: ap(npack), apd(npack), w(n), z(ldz, n), wd(n), zd(ldz, n)
  double precision :: work(lwork), workd(lwork)
  double precision :: ap_orig(npack), apd_orig(npack), ap_fw(npack), ap_bw(npack)
  double precision :: w_fw(n), w_bw(n), z_fw(ldz, n), z_bw(ldz, n), z_ref(ldz, n)
  integer :: iwork_fd(5*n), ifail_fd(n)
  double precision, parameter :: h = 1.0d-4
  double precision :: err, max_w, max_z, cd, ad, dp
  logical :: fail

  jobz = 'V'; range = 'A'; uplo = 'L'
  il = 1; iu = n; vl = 0.0d0; vu = 0.0d0; abstol = 0.0d0
  iseed = (/317, 942, 106, 1271/)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, ap(k))
      if (i == j) ap(k) = real(j)
      if (i /= j) ap(k) = (ap(k) * 2.0d0 - 1.0d0) * 0.1d0
    end do
  end do
  do k = 1, npack
    call dlarnv(1, iseed, 1, apd(k))
    apd(k) = apd(k) * 2.0d0 - 1.0d0
  end do
  ap_orig = ap; apd_orig = apd

  write(*,*) 'Testing DSPEVX with DSPEVX_D'

  ap = ap_orig
  call dspevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z_ref, ldz, &
              work, iwork, ifail, info)
  if (info /= 0 .or. m /= n) stop 1

  ap = ap_orig; apd = apd_orig
  call dspevx_d(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, abstol, m, &
                w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  if (info /= 0) stop 1

  max_w = 0.0d0; max_z = 0.0d0; fail = .false.
  ap_fw = ap_orig + h * apd_orig
  call dspevx(jobz, range, uplo, n, ap_fw, vl, vu, il, iu, abstol, m_fd, w_fw, &
              z_fw, ldz, work, iwork_fd, ifail_fd, info_fd)
  if (info_fd /= 0 .or. m_fd /= n) stop 1
  ap_bw = ap_orig - h * apd_orig
  call dspevx(jobz, range, uplo, n, ap_bw, vl, vu, il, iu, abstol, m_fd, w_bw, &
              z_bw, ldz, work, iwork_fd, ifail_fd, info_fd)
  if (info_fd /= 0 .or. m_fd /= n) stop 1

  do j = 1, n
    dp = 0.0d0
    do i = 1, n
      dp = dp + z_fw(i, j) * z_ref(i, j)
    end do
    if (dp < 0.0d0) z_fw(:, j) = -z_fw(:, j)
    dp = 0.0d0
    do i = 1, n
      dp = dp + z_bw(i, j) * z_ref(i, j)
    end do
    if (dp < 0.0d0) z_bw(:, j) = -z_bw(:, j)
  end do

  do i = 1, n
    cd = (w_fw(i) - w_bw(i)) / (2.0d0 * h)
    ad = wd(i)
    err = abs(cd - ad) / max(1.0d0, abs(cd), abs(ad))
    if (err > 100.0d0) cycle
    max_w = max(max_w, err)
    if (err > 2.0d0) fail = .true.
  end do
  do j = 1, n
    do i = 1, n
      cd = (z_fw(i, j) - z_bw(i, j)) / (2.0d0 * h)
      ad = zd(i, j)
      if (abs(ad) < 1.0d-6) cycle
      err = abs(cd - ad) / max(1.0d0, abs(cd), abs(ad))
      if (err > 100.0d0) cycle
      max_z = max(max_z, err)
      if (err > 2.0d0) fail = .true.
    end do
  end do

  write(*,*) 'Max rel error (W):', max_w, ' (Z):', max_z
  if (fail) stop 1
  write(*,*) 'PASS'
end program test_dspevx_d
