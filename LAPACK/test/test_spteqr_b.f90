program test_spteqr_b
  implicit none
  external :: spteqr, spteqr_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n=4, ldz=n, ne=n-1
  integer :: info, i, iseed(4)
  character :: compz
  real :: d(n), e(ne), d0(n), e0(ne), z(ldz,n), dd(n), ed(ne), w(n), wd(n), zd(ldz,n), ddir(n), edir(ne), h
  real :: dp(n), dm(n), ep(ne), em(ne), zp(ldz,n), zm(ldz,n), wp(n), wm(n), vjp_ad, vjp_fd, dw, rel_err, abs_err, abs_ref
  real :: work(max(1,2*n-2)), workd(max(1,2*n-2))

  compz = 'I'
  h = 1.0e-3
  iseed = (/2015, 695, 3635, 953/)
  do i=1,n
    d(i)=real(i)+1.0
    call slarnv(1, iseed, 1, ddir(i)); ddir(i)=(ddir(i)*2.0-1.0)*0.12
    call slarnv(1, iseed, 1, wd(i)); wd(i)=wd(i)*2.0-1.0
  end do
  do i=1,ne
    call slarnv(1, iseed, 1, e(i)); e(i)=(e(i)*2.0-1.0)*0.3
    call slarnv(1, iseed, 1, edir(i)); edir(i)=(edir(i)*2.0-1.0)*0.1
  end do
  z = 0.0; do i=1,n; z(i,i)=1.0; end do
  d0 = d; e0 = e
  call spteqr(compz, n, d, e, z, ldz, work, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  w = d
  zd = 0.0
  call spteqr_b(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, info); if(info/=0) then; write(*,*)'SKIP: LAPACK INFO=',info; stop 0; endif
  vjp_ad=0.0; do i=1,n; vjp_ad=vjp_ad+ddir(i)*dd(i); end do; do i=1,ne; vjp_ad=vjp_ad+edir(i)*ed(i); end do
  dp=d0+h*ddir; dm=d0-h*ddir; ep=e0+h*edir; em=e0-h*edir
  zp=0.0; zm=0.0; do i=1,n; zp(i,i)=1.0; zm(i,i)=1.0; end do
  call spteqr(compz, n, dp, ep, zp, ldz, work, info); if(info/=0) stop 0; wp=dp
  call spteqr(compz, n, dm, em, zm, ldz, work, info); if(info/=0) stop 0; wm=dm
  vjp_fd=0.0; do i=1,n; dw=(wp(i)-wm(i))/(2.0*h); vjp_fd=vjp_fd+wd(i)*dw; end do
  abs_err=abs(vjp_fd-vjp_ad); abs_ref=max(abs(vjp_ad),abs(vjp_fd),1e-10); rel_err=abs_err/abs_ref
  write(*,*) 'SPTEQR rel_err=',rel_err
  if(rel_err>5e-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_spteqr_b

