! Test program for DSPEVX vector forward mode (DSPEVX_DV)
! Validates by comparing DSPEVX_DV output to central finite differences.
program test_dspevx_dv
  use test_precheck_common, only: make_well_separated_packed_dp
  implicit none
  external :: dspevx, dspevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, ldz = n, ndir = 2, npack = n*(n+1)/2, lwork = 8*n
  character :: jobz, range, uplo
  integer :: info, m, idir, i, j, k, iseed(4), il, iu
  double precision :: vl, vu, abstol
  double precision :: ap(npack), apd(npack, ndir), w(n), z(ldz, n), wd(ndir, n), zd(ndir, ldz, n)
  double precision :: work(lwork), workd(ndir, lwork)
  integer :: iwork(5*n), ifail(n)
  double precision :: ap_orig(npack), ap_dir(npack, ndir)
  double precision :: ap_plus(npack), ap_minus(npack)
  double precision :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd, info_fd
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result
  double precision :: dot_val
  logical :: has_large_errors

  jobz = 'V'
  range = 'I'
  uplo = 'L'
  il = 1
  iu = n
  vl = 0.0d0
  vu = 0.0d0
  abstol = 0.0d0
  iseed = (/4086, 3298, 3502, 901/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, ap(k))
      if (i == j) ap(k) = real(i)
      if (i /= j) ap(k) = (ap(k) * 2.0d0 - 1.0d0) * 0.1
    end do
  end do
  do idir = 1, ndir
    do k = 1, npack
      call dlarnv(1, iseed, 1, apd(k, idir))
      apd(k, idir) = apd(k, idir) * 2.0d0 - 1.0d0
    end do
  end do

  ap_orig = ap
  call make_well_separated_packed_dp(ap_orig, n, uplo)
  ap_dir = apd
  ap = ap_orig

  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a)') 'Testing DSPEVX_DV (vector forward mode)'
  write(*,'(1x,a)') '========================================'
  write(*,'(1x,a,i0)') 'Matrix size (n): ', n
  write(*,'(1x,a,i0)') 'Directions (ndir): ', ndir
  write(*,'(1x,a)') ''

  call dspevx_dv(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
       work, workd, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < n) then
    write(*,*) 'FAIL: DSPEVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    max_err_z = 0.0d0

    ap_plus = ap_orig + 1.0d-4 * ap_dir(1:npack, idir)
    call dspevx(jobz, range, uplo, n, ap_plus, vl, vu, il, iu, abstol, m_fd, w_fwd, z_fwd, ldz, &
         work, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    ap_minus = ap_orig - 1.0d-4 * ap_dir(1:npack, idir)
    call dspevx(jobz, range, uplo, n, ap_minus, vl, vu, il, iu, abstol, m_fd, w_bwd, z_bwd, ldz, &
         work, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd < n) then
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
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0d-4)
      ad_result = wd(idir, i)
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-1) has_large_errors = .true.
    end do

    do j = 1, n
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0d-4)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0d-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 1.0d-1) has_large_errors = .true.
      end do
    end do

    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors'
      stop 1
    end if
  end do

  write(*,'(1x,a)') 'PASS: DSPEVX_DV agrees with finite differences'

  write (*, '(1x,a,es22.14)') 'Max rel err (W): ', max_err_w
  write (*, '(1x,a,es22.14)') 'Max rel err (Z): ', max_err_z

end program test_dspevx_dv
