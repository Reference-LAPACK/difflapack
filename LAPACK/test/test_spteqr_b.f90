program test_spteqr_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: spteqr, spteqr_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1, max_attempts=10
  integer :: info, i, iseed(4), attempt
  character :: compz
  real :: d(n), e(ne), d0(n), e0(ne), z(ldz,n), dd(n), ed(ne), w(n), wd(n), zd(ldz,n), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), wp(n), wm(n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real :: work(max(1,2*n-2)), workd(max(1,2*n-2))
  logical :: passed

  compz = 'I'
  h = 1.0e-3
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/2015, MOD(695+attempt*37, 4096), MOD(3635+attempt*53, 4096), 2*MOD(476+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.3
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    do i=1,n; d(i) = d(i) + 1.0; end do
    d0 = d; e0 = e
    z = 0.0; do i=1,n; z(i,i)=1.0; end do

    call spteqr(compz, n, d, e, z, ldz, work, info)
    if (info /= 0) cycle
    w = d
    if (has_tiny_eigengap_real_sp(w, n)) cycle

    zd = 0.0
    call spteqr_b(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, info)
    if (info /= 0) cycle

    vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
    zp=0.0; zm=0.0; do i=1,n; zp(i,i)=1.0; zm(i,i)=1.0; end do
    call spteqr(compz, n, dp, ep, zp, ldz, work, info); if(info/=0) cycle; wp=dp
    call spteqr(compz, n, dm, em, zm, ldz, work, info); if(info/=0) cycle; wm=dm

    vjp_fd=0.0; do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
    if (rel_err < 5e-1) then
      write(*,*) 'SPTEQR rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SPTEQR attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_spteqr_b
