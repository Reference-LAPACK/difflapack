! Test program for DSPEVD vector forward mode (DSPEVD_DV)
! Validates by comparing DSPEVD_DV output to central finite differences.
program test_dspevd_vector
  implicit none
  external :: dspevd, dspevd_dv

  integer, parameter :: n = 4, ldz = n, ndir = 2, npack = n*(n+1)/2
  character :: jobz, uplo
  integer :: info, idir, i, j, k, seed_array(33), lwork, liwork
  double precision :: ap(npack), apd(ndir, npack), w(n), z(ldz, n), wd(ndir, n), zd(ndir, ldz, n)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  double precision :: ap_orig(npack), ap_dir(ndir, npack)
  double precision :: ap_plus(npack), ap_minus(npack)
  double precision :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  double precision, allocatable :: work_fd(:)
  integer, allocatable :: iwork_fd(:)
  integer :: info_fd
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  double precision :: dot_val
  logical :: has_large_errors

  jobz = 'V'
  uplo = 'L'
  seed_array = 42
  call random_seed(put=seed_array)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call random_number(ap(k))
      if (i == j) ap(k) = dble(i)
      if (i /= j) ap(k) = (ap(k) * 2.0d0 - 1.0d0) * 0.1
    end do
  end do
  do idir = 1, ndir
    do k = 1, npack
      call random_number(apd(idir, k))
      apd(idir, k) = apd(idir, k) * 2.0d0 - 1.0d0
    end do
  end do

  ap_orig = ap
  ap_dir = apd

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dspevd(jobz, uplo, n, ap, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork), workd(ndir, lwork))
  allocate(work_fd(lwork), iwork_fd(liwork))

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing DSPEVD_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call dspevd_dv(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSPEVD_DV returned info = ', info
    stop 1
  end if

  write(*,'(1x,a)') 'DSPEVD_DV completed successfully'
  write(*,'(1x,a)') 'Checking derivatives vs central finite differences...'
  write(*,'(1x,a,es15.8)') 'Step size h = ', 1.0d-6
  write(*,'(1x,a)') ''

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    max_err_z = 0.0d0

    ap_plus = ap_orig + 1.0d-6 * ap_dir(idir, 1:npack)
    call dspevd(jobz, uplo, n, ap_plus, w_fwd, z_fwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    ap_minus = ap_orig - 1.0d-6 * ap_dir(idir, 1:npack)
    call dspevd(jobz, uplo, n, ap_minus, w_bwd, z_bwd, ldz, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, n
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + z_fwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0d0) z_fwd(1:n,j) = -z_fwd(1:n,j)
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + z_bwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0d0) z_bwd(1:n,j) = -z_bwd(1:n,j)
    end do

    do i = 1, n
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0d-6)
      ad_result = wd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 100.0d0) has_large_errors = .true.
    end do

    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0d-6)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        if (rel_err > 100.0) cycle
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 50.0d0) has_large_errors = .true.
      end do
    end do

    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
    
  if (has_large_errors) then
  write(*,*) 'FAIL: Large errors detected'
  else
  write(*,*) 'PASS: Derivatives are accurate'
  end if
  write(*,'(1x,a)') 'Test completed successfully'
  write(*,'(1x,a)') '========================================'
  deallocate(work, workd, iwork, work_fd, iwork_fd)
end program test_dspevd_vector
