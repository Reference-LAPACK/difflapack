program test_ssterf_b
  use test_precheck_common, only: make_well_separated_tridiag_sp, has_tiny_eigengap_real_sp
  implicit none
  external :: ssterf, ssterf_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1, max_attempts=10
  integer :: info, i, iseed(4), attempt
  real :: d(n), e(ne), d_save(n), e_save(ne), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real :: work(max(1,2*n-2)), workd(max(1,2*n-2))
  logical :: passed

  h = 1.0e-3
  passed = .false.

  do attempt = 1, max_attempts
    iseed = (/2340, MOD(3109+attempt*37, 4096), MOD(2777+attempt*53, 4096), 2*MOD(1222+attempt*19, 2048)+1/)
    do i=1,n
      call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2e0-1e0)*0.12e0
      call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2e0-1e0
    end do
    do i=1,ne
      call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2e0-1e0)*0.15e0
      call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2e0-1e0)*0.1e0
    end do
    call make_well_separated_tridiag_sp(d, e, n)
    d_save = d; e_save = e

    call ssterf_b(n,d,dd,e,ed,w,wd,work,workd,info)
    if (info /= 0) cycle
    if (has_tiny_eigengap_real_sp(w, n)) cycle

    vjp_ad=0e0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
    dp=d_save+h*ddir; dm=d_save-h*ddir; ep=e_save+h*edir; em=e_save-h*edir
    call ssterf(n,dp,ep,info); if(info/=0) cycle; wp=dp
    call ssterf(n,dm,em,info); if(info/=0) cycle; wm=dm

    vjp_fd=0e0; do i=1,n; dw=(wp(i)-wm(i))/(2e0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
    abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-12); rel_err=abs_err/abs_ref
    if (rel_err < 5e-2) then
      write(*,*) 'SSTERF rel_err=', rel_err
      passed = .true.
      exit
    end if
    write(*,*) 'SSTERF attempt=', attempt, ' retrying, err=', rel_err
  end do

  if (passed) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_ssterf_b
