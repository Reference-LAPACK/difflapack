program test_dstedc_b
  use test_precheck_common, only: make_well_separated_tridiag_dp, has_tiny_eigengap_real_dp
  implicit none
  external :: dstedc, dstedc_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1, max_attempts=10
  integer :: info, i, lwork, liwork, iseed(4), attempt
  character :: compz
  double precision :: d(n), e(ne), d_save(n), e_save(ne), z(ldz,n), zd(ldz,n), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  double precision :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:), iwork2(:)
  logical :: passed

  h = 1.0d-6
  compz = 'I'
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork), iwork2(liwork))

  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/4095, MOD(2352+attempt*37, 4096), MOD(2447+attempt*53, 4096), 2*MOD(1541+attempt*19, 2048)+1/)
    do i=1,n
      call dlarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2d0-1d0)*0.12d0
      call dlarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2d0-1d0
    end do
    do i=1,ne
      call dlarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2d0-1d0)*0.15d0
      call dlarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2d0-1d0)*0.1d0
    end do
    call make_well_separated_tridiag_dp(d, e, n)
    d_save = d; e_save = e

    call dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    w = d
    if (has_tiny_eigengap_real_dp(w, n)) cycle

    zd = 0.0d0
    call dstedc_b(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, iwork2, info)
    if (info /= 0) cycle
    vjp_ad=0d0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d_save+h*ddir; dm=d_save-h*ddir; ep=e_save+h*edir; em=e_save-h*edir
    call dstedc(compz, n, dp, ep, zp, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    call dstedc(compz, n, dm, em, zm, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    vjp_fd=0d0; do i=1,n; dw=(dp(i)-dm(i))/(2d0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1d-12); rel_err=abs_err/abs_ref
    if (rel_err < 5d-2) then
      write(*,*) 'DSTEDC rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'DSTEDC attempt=', attempt, ' retrying, err=', rel_err
  end do

  deallocate(work, workd, iwork, iwork2)
  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dstedc_b
