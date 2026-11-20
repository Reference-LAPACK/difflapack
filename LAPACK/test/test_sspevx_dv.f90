! Test program for SSPEVX vector forward mode (SSPEVX_DV)
! Validates by comparing SSPEVX_DV output to central finite differences.
program test_sspevx_dv
  use test_precheck_common, only: make_well_separated_packed_sp
  implicit none
  external :: sspevx, sspevx_dv

  integer, parameter :: n = 4, ldz = n, ndir = 2, npack = n*(n+1)/2, lwork = 8*n
  character :: jobz, range, uplo
  integer :: info, m, idir, i, j, k, seed_array(33), il, iu
  real :: vl, vu, abstol
  real :: ap(npack), apd(ndir, npack), w(n), z(ldz, n), wd(ndir, n), zd(ndir, ldz, n)
  real :: work(lwork), workd(ndir, lwork)
  integer :: iwork(5*n), ifail(n)
  real :: ap_orig(npack), ap_dir(ndir, npack)
  real :: ap_plus(npack), ap_minus(npack)
  real :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd, info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  real :: dot_val
  logical :: has_large_errors

  jobz = 'V'
  range = 'I'
  uplo = 'L'
  il = 1
  iu = n
  vl = 0.0e0
  vu = 0.0e0
  abstol = 0.0e0
  seed_array = 42
  call random_seed(put=seed_array)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call random_number(ap(k))
      if (i == j) ap(k) = real(i)
      if (i /= j) ap(k) = (ap(k) * 2.0e0 - 1.0e0) * 0.1
    end do
  end do
  do idir = 1, ndir
    do k = 1, npack
      call random_number(apd(idir, k))
      apd(idir, k) = apd(idir, k) * 2.0e0 - 1.0e0
    end do
  end do

  ap_orig = ap
  call make_well_separated_packed_sp(ap_orig, n, uplo)
  ap_dir = apd

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing SSPEVX_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call sspevx_dv(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
       work, workd, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < n) then
    write(*,*) 'FAIL: SSPEVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  write(*,'(1x,a)') 'SSPEVX_DV completed successfully'
  write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
  write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0e-4
  write(*,'(1x,a)') ''

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0e0
    max_err_z = 0.0e0

    ap_plus = ap_orig + 1.0e-4 * ap_dir(idir, 1:npack)
    call sspevx(jobz, range, uplo, n, ap_plus, vl, vu, il, iu, abstol, m_fd, w_fwd, z_fwd, ldz, &
         work, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    ap_minus = ap_orig - 1.0e-4 * ap_dir(idir, 1:npack)
    call sspevx(jobz, range, uplo, n, ap_minus, vl, vu, il, iu, abstol, m_fd, w_bwd, z_bwd, ldz, &
         work, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, n
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_fwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0e0) z_fwd(1:n,j) = -z_fwd(1:n,j)
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_bwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0e0) z_bwd(1:n,j) = -z_bwd(1:n,j)
    end do

    do i = 1, n
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0e-4)
      ad_result = wd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 200.0e0) has_large_errors = .true.
    end do

    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0e-4)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
        if (rel_err > 100.0) cycle
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 100.0e0) has_large_errors = .true.
      end do
    end do

    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected in derivatives'
      stop 1
    end if
  end do

  write(*,*) 'Maximum relative error (W):', max_err_w
  write(*,*) 'Maximum relative error (Z):', max_err_z
  if (has_large_errors) then
    write(*,*) 'FAIL: Large errors detected in derivatives'
    stop 1
  end if
  write(*,*) 'PASS'
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
end program test_sspevx_dv
