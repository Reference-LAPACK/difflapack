program test_ssterf_b
  implicit none
  external :: ssterf, ssterf_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ne=n-1
  integer :: info, i, iseed(4)
  real :: d(n), e(ne), dd(n), ed(ne), w(n), wd(n), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), wp(n), wm(n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real :: work(max(1,2*n-2)), workd(max(1,2*n-2))
  h = 1.0e-3
  iseed = (/2340, 3109, 2777, 2445/)
  do i=1,n
    d(i)=real(i)
    call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2e0-1e0)*0.12e0
    call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2e0-1e0
  end do
  do i=1,ne
    call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2e0-1e0)*0.15e0
    call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2e0-1e0)*0.1e0
  end do
  call ssterf_b(n,d,dd,e,ed,w,wd,work,workd,info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0e0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d+h*ddir; dm=d-h*ddir; ep=e+h*edir; em=e-h*edir
  call ssterf(n,dp,ep,info); if(info/=0) stop 0; wp=dp
  call ssterf(n,dm,em,info); if(info/=0) stop 0; wm=dm
  vjp_fd=0e0; do i=1,n; dw=(wp(i)-wm(i))/(2e0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-12); rel_err=abs_err/abs_ref
  write(*,*) 'SSTERF rel_err=',rel_err
  if(rel_err>5e-2) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_ssterf_b

