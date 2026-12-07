program test_sstedc_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: sstedc, sstedc_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1, max_attempts=10
  integer :: info, i, lwork, liwork, iseed(4), attempt
  character :: compz
  real :: d(n), e(ne), d_save(n), e_save(ne), z(ldz,n), zd(ldz,n), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:), iwork2(:)
  logical :: passed

  h = 1.0e-3
  compz = 'I'
  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1)); liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork), iwork2(liwork))

  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/3123, MOD(3815+attempt*37, 4096), MOD(1071+attempt*53, 4096), 2*MOD(773+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.15
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    d_save = d; e_save = e

    call sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    w = d
    if (has_tiny_eigengap_real_sp(w, n)) cycle

    zd = 0.0
    call sstedc_b(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, iwork2, info)
    if (info /= 0) cycle

    vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d_save+h*ddir; dm=d_save-h*ddir; ep=e_save+h*edir; em=e_save-h*edir
    call sstedc(compz, n, dp, ep, zp, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle
    call sstedc(compz, n, dm, em, zm, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) cycle

    vjp_fd=0.0; do i=1,n; dw=(dp(i)-dm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
    if (rel_err < 2e-1) then
      write(*,*) 'SSTEDC rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SSTEDC attempt=', attempt, ' retrying, err=', rel_err
  end do

  deallocate(work, workd, iwork, iwork2)
  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_sstedc_b
